"""Regression tests for sample identity and dosage."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from acquire import choose_samples, fastq_record
from match_samples import fam_ids
from population import marker_dosage
from published_alleles import PublishedVariants
from variants import annotations
import gzip
import io

import pandas as pd


class WorkflowTests(unittest.TestCase):
    def test_selection_rejects_ambiguous_alias(self):
        eligible = pd.DataFrame({"canonical_id": ["AAA", "BBB"], "isolate_name": ["X", "Y"]})

        def run(alias, accession):
            return dict(sample_alias="sample_BCM_4932_" + alias, run_accession=accession,
                        sample_accession="s" + accession, library_layout="PAIRED",
                        fastq_ftp="r1;r2", fastq_md5="a;b", fastq_bytes="10;12")

        runs = [run("X,Y", "ERR1"), run("X", "ERR2"), run("Y", "ERR3")]
        selected = choose_samples(runs, eligible, {"AAA", "BBB"}, {"BBB"}, 1)
        self.assertEqual(selected[0]["run_accession"], "ERR3")

    def test_fam_rejects_repeated_iid(self):
        with tempfile.TemporaryDirectory() as path:
            fam = Path(path) / "source.fam"
            fam.write_text("F1 A 0 0 0 -9\nF2 A 0 0 0 -9\n")
            with self.assertRaisesRegex(ValueError, "duplicado"):
                fam_ids(fam)

    def test_fastq_pair_identifier(self):
        mate = io.BytesIO(b"@pair/2 extra\nAC\n+\nII\n")
        identifier, record = fastq_record(mate)
        self.assertEqual(identifier, b"@pair")
        self.assertTrue(record.endswith(b"II\n"))

    def test_bed_reads_effect_allele(self):
        with tempfile.TemporaryDirectory() as path:
            bed, bim, fam = [Path(path) / f"test.{ext}" for ext in ("bed", "bim", "fam")]
            bed.write_bytes(bytes([108, 27, 1, 0b01111000]))
            bim.write_text("1 rsA 0 25 A G\n")
            fam.write_text("0 A 0 0 0 -9\n0 B 0 0 0 -9\n0 C 0 0 0 -9\n0 D 0 0 0 -9\n")
            self.assertEqual(marker_dosage(bed, bim, fam, "rsA", "A").DOSAGE.iloc[:3].to_list(), [2, 1, 0])
            self.assertEqual(marker_dosage(bed, bim, fam, "rsA", "G").DOSAGE.iloc[:3].to_list(), [0, 1, 2])

    def test_annotations_read_info_from_multisample_vcf(self):
        with tempfile.TemporaryDirectory() as path:
            folder = Path(path)
            vcf = folder / "test.vcf.gz"
            with gzip.open(vcf, "wt") as handle:
                handle.write("I\t50\tI:50:A:C\tA\tC\t99\tPASS\tANN=C|missense_variant|MODERATE|GENE|ID\tGT\t0/1\t0/0\n")
            statistics = folder / "counts.tsv"
            statistics.write_text("stage\tvariants\nFinal\t1\n")
            table = folder / "annotations.tsv"
            annotations(vcf, table, statistics, folder / "filter.png", folder / "effects.png")
            observed = pd.read_csv(table, sep="\t").iloc[0]
            self.assertEqual((observed.gene, observed.consequence), ("GENE", "missense_variant"))

    def test_gvcf_sort_key(self):
        self.assertEqual(PublishedVariants.key(b"chromosome16\t435\trs1"), (16, 435))
        self.assertIsNone(PublishedVariants.key(b"##fileformat=VCFv4.1"))


if __name__ == "__main__":
    unittest.main()
