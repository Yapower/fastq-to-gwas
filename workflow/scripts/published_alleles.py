"""Look up a small set of sites in the publisher's BGZF gVCF with HTTP Range."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import re
import struct
import time
from urllib.request import Request, urlopen
import zlib

BLOCK = b"\x1f\x8b\x08\x04"
CONTIG = re.compile(rb"^chromosome([0-9]+)$")


class PublishedVariants:
    def __init__(self, url):
        self.url = url
        header_bytes, self.size = self.read_range(0, 524288)
        self.header = next(row.split(b"\t") for row in self.lines(header_bytes, from_start=True)
                           if row.startswith(b"#CHROM\t"))
        self.samples = [sample.decode() for sample in self.header[9:]]

    @lru_cache(maxsize=128)
    def read_range(self, first, count):
        for attempt in range(3):
            try:
                request = Request(self.url, headers={"Range": f"bytes={first}-{first + count - 1}"})
                with urlopen(request, timeout=45) as response:
                    content_range = response.headers.get("Content-Range", "")
                    match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", content_range)
                    if response.status != 206 or not match or int(match[1]) != first:
                        raise OSError(f"Rango BGZF incorrecto: {content_range}")
                    data = response.read()
                    if len(data) != int(match[2]) - first + 1:
                        raise OSError("Rango BGZF incompleto")
                    return data, int(match[3])
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)

    @staticmethod
    def lines(data, from_start=False):
        pos = 0
        blocks = []
        while pos + 18 <= len(data):
            start = data.find(BLOCK, pos)
            if start < 0 or start + 18 > len(data):
                break
            if data[start + 10:start + 16] != b"\x06\x00BC\x02\x00":
                pos = start + 1
                continue
            stop = start + 1 + struct.unpack_from("<H", data, start + 16)[0]
            if stop > len(data):
                break
            try:
                blocks.append(zlib.decompress(data[start:stop], wbits=31))
            except zlib.error:
                pos = start + 1
                continue
            pos = stop
        return b"".join(blocks).split(b"\n")[0 if from_start else 1:-1]

    @staticmethod
    def key(line):
        prefix = line.split(b"\t", 2)
        if len(prefix) < 3:
            return None
        match = CONTIG.match(prefix[0])
        if match and prefix[1].isdigit():
            return int(match[1]), int(prefix[1])
        return None

    @lru_cache(maxsize=128)
    def anchor(self, offset):
        for line in self.lines(self.read_range(offset, 262144)[0], from_start=offset == 0):
            key = self.key(line)
            if key is not None:
                return key
        return (99, 0)

    def lookup(self, chrom_position):
        left, right = 0, self.size
        while right - left > 524288:
            midpoint = (left + right) // 2
            if self.anchor(midpoint) < chrom_position:
                left = midpoint
            else:
                right = midpoint
        start = max(left - 262144, 0)
        data, _ = self.read_range(start, min(self.size - start, right + 1048576 - start))
        result = []
        for line in self.lines(data, from_start=start == 0):
            if self.key(line) == chrom_position:
                fields = line.decode().split("\t")
                if fields[3] in "ACGT" and fields[4] in "ACGT" and len(fields[3]) == len(fields[4]) == 1:
                    result.append(fields)
        if len(result) > 1:
            raise ValueError(f"SNP publicado ambiguo en {chrom_position}")
        return result[0] if result else None

    def lookup_many(self, coordinates):
        with ThreadPoolExecutor(max_workers=5) as executor:
            return list(executor.map(self.lookup, coordinates))


def resolve_effect(row, original, sample_names, dosage):
    gt_index = original[8].split(":").index("GT")
    vcf_values = {}
    for name, call in zip(sample_names, original[9:], strict=True):
        fields = call.split(":")
        if gt_index >= len(fields):
            continue
        genotype = fields[gt_index].replace("|", "/").split("/")
        if len(genotype) == 2 and all(allele in {"0", "1"} for allele in genotype):
            vcf_values[name] = sum(allele == "1" for allele in genotype)
    pairs = [(int(record.DOSAGE), vcf_values[record.IID]) for record in dosage.itertuples()
             if record.IID in vcf_values and record.DOSAGE == record.DOSAGE]
    alt_matches = sum(first == second for first, second in pairs)
    ref_matches = sum(first == 2 - second for first, second in pairs)
    if len(pairs) < 20 or max(alt_matches, ref_matches) / len(pairs) < .95 or abs(alt_matches-ref_matches) < 10:
        raise ValueError(f"Codificación alélica imposible de verificar para {row.SNP}")
    return (original[4] if alt_matches > ref_matches else original[3]), len(pairs), max(alt_matches, ref_matches)
