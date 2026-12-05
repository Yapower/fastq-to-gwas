"""Validate sample identities and summarize values measured by the raw-read workflow."""
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from acquire import ROMAN, sample_table, write_rows


def qc_reads(manifest, destination, *reports):
    summary = []
    for sample, report in zip(sample_table(manifest), reports, strict=True):
        fastp = json.loads(Path(report).read_text())["summary"]
        before = fastp["before_filtering"]
        after = fastp["after_filtering"]
        summary.append(dict(canonical_id=sample["sample_id"], run_accession=sample["run_accession"],
                            reads_before=before["total_reads"], reads_after=after["total_reads"],
                            q20_before=before["q20_rate"], q20_after=after["q20_rate"],
                            q30_before=before["q30_rate"], q30_after=after["q30_rate"]))
    write_rows(destination, summary)


def qc_bams(manifest, destination, mapped, depth, breadth, *reports):
    summary = []
    for sample, report in zip(sample_table(manifest), reports, strict=True):
        coverage = pd.read_csv(report, sep="\t").set_index("#rname")
        flag = Path(report.removesuffix(".coverage.tsv") + ".flagstat.txt").read_text()
        match = re.search(r"^\d+ \+ \d+ mapped \(([0-9.]+)%", flag, re.M)
        percent = float(match.group(1)) if match else 0
        if set(coverage.index) != set(ROMAN):
            raise ValueError(f"Cobertura incompleta para {sample['sample_id']}")
        lengths = coverage.endpos - coverage.startpos + 1
        mean = (coverage.meandepth * lengths).sum() / lengths.sum()
        minimum = coverage.coverage.min()
        passed = percent >= float(mapped) and mean >= float(depth) and minimum >= float(breadth)
        summary.append(dict(canonical_id=sample["sample_id"], mapped_percent=percent,
                            mean_depth=round(mean, 3), min_chromosome_breadth=minimum, qc_pass=bool(passed)))
    write_rows(destination, summary)
    failures = [row["canonical_id"] for row in summary if not row["qc_pass"]]
    if failures:
        raise ValueError("Cepas por debajo de los umbrales de alineamiento: " + ", ".join(failures))


def validate_samples(manifest, vcf_ids):
    expected = {row["sample_id"] for row in sample_table(manifest)}
    observed = Path(vcf_ids).read_text().splitlines()
    if len(observed) != len(expected) or set(observed) != expected:
        raise ValueError(f"Las muestras del VCF difieren del manifiesto. Encontradas: {observed}")


def filter_counts(destination, *paths):
    stages = ["Llamado conjunto", "Normalización", "QUAL ≥ 30", "SNP bialélicos", "Genotipo y datos faltantes"]
    summary = []
    for label, path in zip(stages, paths, strict=True):
        result = subprocess.run(["bcftools", "stats", path], check=True, text=True, capture_output=True)
        count = next(line.split("\t")[-1] for line in result.stdout.splitlines()
                     if "\tnumber of records:\t" in line)
        summary.append(dict(stage=label, variants=int(count)))
    write_rows(destination, summary)


def annotations(vcf, destination, statistics, filtered_plot, consequence_plot):
    rows = []
    with gzip.open(vcf, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, marker, ref, alt, _, _, info = line.rstrip("\n").split("\t", 8)[:8]
            ann = next((value[4:] for value in info.split("\t")[0].split(";") if value.startswith("ANN=")), "")
            for record in ann.split(","):
                fields = record.split("|")
                if len(fields) >= 5:
                    rows.append((marker, chrom, int(pos), ref, alt, fields[3], fields[4], fields[1], fields[2]))
            if not ann:
                rows.append((marker, chrom, int(pos), ref, alt, "", "", "sin_anotacion", ""))
    columns = ["variant_id", "chrom", "pos", "ref", "alt", "gene", "gene_id", "consequence", "impact"]
    frame = pd.DataFrame(rows, columns=columns)
    if frame.empty:
        raise ValueError("El VCF anotado está vacío")
    frame.to_csv(destination, sep="\t", index=False)
    stats = pd.read_csv(statistics, sep="\t")
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.barh(stats.stage, stats.variants, color="#246d76")
    ax.invert_yaxis()
    ax.set(xlabel="Número de registros", title="Retención de variantes por etapa")
    fig.tight_layout()
    fig.savefig(filtered_plot, dpi=160)
    plt.close(fig)

    counts = (frame.assign(consequence=frame.consequence.str.split("&")).explode("consequence")
              .drop_duplicates(["variant_id", "consequence"]).consequence.value_counts().head(14).sort_values())
    fig, ax = plt.subplots(figsize=(8, 5))
    counts.plot.barh(ax=ax, color="#3b6889")
    ax.set(xlabel="Variantes únicas por consecuencia", title="Consecuencias predichas por SnpEff")
    fig.tight_layout()
    fig.savefig(consequence_plot, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    functions = (qc_reads, qc_bams, validate_samples, filter_counts, annotations)
    {function.__name__: function for function in functions}[sys.argv[1]](*sys.argv[2:])
