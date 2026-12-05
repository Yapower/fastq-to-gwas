"""Download and validate the public inputs used by Snakemake."""
import csv
import gzip
import hashlib
from pathlib import Path
import re
import shutil
import sys
import tarfile
import tempfile
import time
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import pandas as pd

ROMAN = "I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI".split()
ENA_FIELDS = ("run_accession", "sample_accession", "sample_alias", "library_layout",
              "fastq_ftp", "fastq_md5", "fastq_bytes")


def fetch(url, destination):
    destination = Path(destination)
    pending = destination.with_name(destination.name + ".part")
    destination.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(3):
        try:
            with urlopen(url, timeout=90) as response, pending.open("wb") as handle:
                shutil.copyfileobj(response, handle)
                expected = response.headers.get("Content-Length")
            if expected and pending.stat().st_size != int(expected):
                raise OSError(f"Descarga incompleta: {url}")
            pending.replace(destination)
            return
        except (OSError, URLError):
            pending.unlink(missing_ok=True)
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def reference(fasta, gff, gtf, out_fa, out_gff, out_gtf):
    with tempfile.TemporaryDirectory() as temporary:
        raw_fa = Path(temporary) / "ref.gz"
        raw_gff = Path(temporary) / "genes.gz"
        fetch(fasta, raw_fa)
        fetch(gff, raw_gff)
        seen = set()
        lengths = {chrom: 0 for chrom in ROMAN}
        with gzip.open(raw_fa, "rt") as source, open(out_fa, "w") as dest:
            keep = False
            for line in source:
                if line.startswith(">"):
                    chrom = line[1:].split()[0]
                    keep = chrom in ROMAN
                    if keep:
                        if chrom in seen:
                            raise ValueError(f"Cromosoma repetido: {chrom}")
                        seen.add(chrom)
                        dest.write(f">{chrom}\n")
                elif keep:
                    lengths[chrom] += len(line.strip())
                    dest.write(line)
        if seen != set(ROMAN) or not all(lengths.values()):
            raise ValueError(f"Referencia incompleta: {set(ROMAN) - seen}")
        annotated = set()
        declared = {}
        with gzip.open(raw_gff, "rt") as source, open(out_gff, "w") as dest:
            for line in source:
                if line.startswith("##FASTA"):
                    break
                if line.startswith("##sequence-region"):
                    _, chrom, start, end = line.split()
                    if chrom not in seen:
                        continue
                    declared[chrom] = int(end) - int(start) + 1
                if line.startswith("#"):
                    dest.write(line)
                elif line.split("\t")[0] in seen:
                    annotated.add(line.split("\t")[0])
                    dest.write(line)
        if annotated != seen or lengths != declared:
            raise ValueError("Los cromosomas o sus longitudes difieren entre FASTA y GFF3")
        raw_gtf = Path(temporary) / "genes.gtf.gz"
        fetch(gtf, raw_gtf)
        seen_gtf = set()
        with gzip.open(raw_gtf, "rt") as source, open(out_gtf, "w") as dest:
            for line in source:
                chrom = line.split("\t", 1)[0]
                if line.startswith("#") or chrom in seen:
                    dest.write(line)
                if chrom in seen:
                    seen_gtf.add(chrom)
        if seen_gtf != seen:
            raise ValueError("La anotación GTF no cubre los 16 cromosomas de la referencia")


def genotypes(base, bed, bim, fam):
    with tempfile.TemporaryDirectory() as temporary:
        archive = Path(temporary) / "matrix.tar.gz"
        fetch(base + "/1011GWASMatrix.tar.gz", archive)
        with tarfile.open(archive) as handle:
            groups = {}
            for member in handle.getmembers():
                path = Path(member.name)
                if member.isfile() and path.suffix in (".bed", ".bim", ".fam"):
                    groups.setdefault(path.with_suffix(""), {})[path.suffix] = member
            complete = [members for members in groups.values() if len(members) == 3]
            if len(complete) != 1:
                raise ValueError("El archivo publicado debe contener un solo trío BED/BIM/FAM")
            for extension, destination in zip((".bed", ".bim", ".fam"), (bed, bim, fam)):
                with handle.extractfile(complete[0][extension]) as source, open(destination, "wb") as dest:
                    shutil.copyfileobj(source, dest)


def phenotypes(path):
    table = pd.read_csv(path, sep="\t", index_col=0, dtype=str)
    table.index = table.index.str.strip()
    table.columns = table.columns.str.strip()
    if not table.index.is_unique or not table.columns.is_unique:
        raise ValueError("Identificadores o nombres de fenotipo duplicados")
    numeric = table.apply(pd.to_numeric, errors="coerce")
    return numeric.replace([float("inf"), -float("inf")], float("nan"))


def sample_table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_rows(path, rows):
    if not rows:
        raise ValueError(f"Tabla vacía: {path}")
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def range_prefix(url, size, destination):
    request = Request(url, headers={"Range": f"bytes=0-{size - 1}"})
    for attempt in range(3):
        try:
            with urlopen(request, timeout=120) as response, open(destination, "wb") as handle:
                header = response.headers.get("Content-Range", "")
                span = re.fullmatch(r"bytes 0-(\d+)/(\d+)", header)
                if response.status != 206 or not span or int(span[1]) + 1 != min(size, int(span[2])):
                    raise OSError(f"El servidor no entregó el rango solicitado: {header}, {url}")
                shutil.copyfileobj(response, handle, length=1024 * 1024)
            if Path(destination).stat().st_size != int(span[1]) + 1:
                raise OSError(f"Rango incompleto: {url}")
            return
        except (OSError, URLError):
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def fastq_record(handle):
    header, sequence, plus, quality = (handle.readline() for _ in range(4))
    if not header.startswith(b"@") or not plus.startswith(b"+") or not quality or len(sequence) != len(quality):
        raise ValueError("Registro FASTQ incompleto o inválido")
    name = re.sub(rb"/[12]$", b"", header.split()[0])
    return name, header + sequence + plus + quality


def read_subset(row, pair_count, probe_bytes, outputs):
    with tempfile.TemporaryDirectory() as directory:
        paths = [Path(directory) / f"source{mate}.gz" for mate in (1, 2)]
        for attempt in range(3):
            for mate, path in enumerate(paths, 1):
                range_prefix(row[f"fastq_{mate}"], probe_bytes * 2 ** attempt, path)
            try:
                with gzip.open(paths[0], "rb") as source1, gzip.open(paths[1], "rb") as source2:
                    with gzip.open(outputs[0], "wb", compresslevel=3) as dest1, gzip.open(outputs[1], "wb", compresslevel=3) as dest2:
                        for _ in range(pair_count):
                            name1, read1 = fastq_record(source1)
                            name2, read2 = fastq_record(source2)
                            if name1 != name2:
                                raise ValueError("Los identificadores de los pares FASTQ no coinciden")
                            dest1.write(read1)
                            dest2.write(read2)
                return
            except EOFError:
                if attempt == 2:
                    raise ValueError(f"El rango no contiene {pair_count} pares: {row['run_accession']}") from None


def reads(manifest, slot, pair_count, probe_bytes, *outputs):
    row = sample_table(manifest)[int(slot)]
    for path in outputs:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
    if int(pair_count):
        read_subset(row, int(pair_count), int(probe_bytes), outputs)
        return
    for mate, destination in enumerate(outputs, 1):
        fetch(row[f"fastq_{mate}"], destination)
        with open(destination, "rb") as handle:
            digest = hashlib.file_digest(handle, "md5").hexdigest()
        if digest != row[f"md5_{mate}"]:
            Path(destination).unlink()
            raise ValueError(f"MD5 incorrecto: {row['run_accession']} R{mate}")


def read_group(manifest, slot):
    row = sample_table(manifest)[int(slot)]
    print(r"@RG\tID:" + row["run_accession"] + r"\tSM:" + row["sample_id"] + r"\tPL:ILLUMINA")


def ena_runs(project):
    query = urlencode(dict(accession=project, result="read_run", fields=",".join(ENA_FIELDS), limit=0), safe=",")
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + query
    with tempfile.TemporaryDirectory() as temporary:
        path = Path(temporary) / "runs.tsv"
        fetch(url, path)
        return sample_table(path)


def isolate_metadata(path):
    table = pd.read_excel(path, sheet_name="Table S1", header=3, dtype=str)
    table = table.rename(columns={"Standardized name": "canonical_id", "Isolate name": "isolate_name"})
    table = table.dropna(subset=["canonical_id"])
    for column in ("canonical_id", "isolate_name", "Ploidy", "Aneuploidies"):
        table[column] = table[column].str.strip()
    if table.canonical_id.duplicated().any():
        raise ValueError("Identificadores canónicos duplicados en la Tabla S1")
    return table


def eligible_isolates(path):
    table = isolate_metadata(path)
    return table.loc[(table.Ploidy == "2") & (table.Aneuploidies.str.lower() == "euploid")]


def choose_samples(runs, eligible, published, trait_values, count):
    names = {}
    for row in eligible.itertuples(index=False):
        for name in (row.canonical_id, row.isolate_name):
            if isinstance(name, str):
                names.setdefault(name.casefold(), set()).add(row.canonical_id)
    candidates = []
    for run in runs:
        if run["library_layout"] != "PAIRED" or not run["sample_accession"]:
            continue
        pairs = [run[field].split(";") for field in ("fastq_ftp", "fastq_md5", "fastq_bytes")]
        if any(len(pair) != 2 or not all(pair) for pair in pairs):
            continue
        alias = re.sub(r"^sample_BCM_4932_", "", run["sample_alias"], flags=re.I)
        matches = set()
        for token in (alias, *re.split(r"[,;]", alias)):
            matches.update(names.get(token.strip().casefold(), ()))
        if len(matches) != 1:
            continue
        sample = next(iter(matches))
        if sample in published and sample in trait_values:
            candidates.append((sum(map(int, pairs[2])), run["run_accession"], sample, run, pairs))
    selected = []
    seen = set()
    accessions = set()
    for size, run_id, sample, run, (urls, digests, _) in sorted(candidates, key=lambda row: row[:3]):
        if sample in seen or run["sample_accession"] in accessions:
            continue
        seen.add(sample)
        accessions.add(run["sample_accession"])
        selected.append(dict(sample_id=sample, run_accession=run_id, sample_accession=run["sample_accession"],
                             ena_alias=run["sample_alias"], fastq_1="https://" + urls[0],
                             fastq_2="https://" + urls[1], md5_1=digests[0], md5_2=digests[1], bytes=size))
        if len(selected) == count:
            return selected
    raise ValueError(f"Se encontraron {len(selected)} cepas elegibles de {count} requeridas")


def manifest(project, count, trait, pheno, fam, metadata, samples, mapping, trait_file):
    table = phenotypes(pheno)
    published = set(pd.read_csv(fam, sep=r"\s+", header=None, dtype=str)[1])
    eligible = eligible_isolates(metadata)
    if trait not in table or table[trait].dropna().nunique() < 3:
        raise ValueError(f"Fenotipo ausente o sin variación suficiente: {trait}")
    selected = choose_samples(ena_runs(project), eligible, published, set(table[trait].dropna().index), int(count))
    write_rows(samples, selected)
    write_rows(mapping, [dict(canonical_id=row["sample_id"], phenotype_id=row["sample_id"],
                              run_accession=row["run_accession"], published_genotype_id=row["sample_id"],
                              ena_alias=row["ena_alias"], ploidy=2, aneuploidy="euploid") for row in selected])
    Path(trait_file).write_text(trait + "\n")


def phenotype_file(base, destination):
    fetch(base + "/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz", destination)


if __name__ == "__main__":
    commands = (fetch, reference, genotypes, reads, read_group, manifest, phenotype_file)
    {command.__name__: command for command in commands}[sys.argv[1]](*sys.argv[2:])
