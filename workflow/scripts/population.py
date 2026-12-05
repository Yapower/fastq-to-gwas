"""Analyze PLINK results, retaining the published marker code and its provenance."""
from pathlib import Path
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2

from acquire import ROMAN, eligible_isolates, phenotypes
from match_samples import eigenvectors, fam_ids


def published_keep(fam, metadata, phenotype, trait, destination):
    source = fam_ids(fam)
    eligible = set(eligible_isolates(metadata).canonical_id)
    has_phenotype = set(phenotypes(phenotype)[trait].dropna().index)
    retained = source.loc[source.IID.isin(eligible & has_phenotype)]
    if len(retained) < 100:
        raise ValueError("Se requieren al menos 100 cepas diploides euploides con fenotipo")
    retained.rename(columns={"FID": "#FID"}).to_csv(destination, sep="\t", index=False)




def marker_dosage(bed, bim, fam, marker, effect):
    markers = pd.read_csv(bim, sep=r"\s+", header=None, dtype=str)
    hits = markers.index[markers[1].eq(marker)]
    if len(hits) != 1:
        raise ValueError(f"Marcador ausente o duplicado: {marker}")
    samples = fam_ids(fam)
    size = (len(samples) + 3) // 4
    with open(bed, "rb") as handle:
        if handle.read(3) != b"\x6c\x1b\x01":
            raise ValueError("BED debe estar ordenado por marcador")
        handle.seek(3 + int(hits[0]) * size)
        packed = handle.read(size)
    if len(packed) != size:
        raise ValueError("BED truncado")
    first, second = markers.loc[hits[0], [4, 5]]
    if effect not in (first, second):
        raise ValueError("Alelo de efecto ausente en BIM")
    code_to_dosage = [2, np.nan, 1, 0] if effect == first else [0, np.nan, 1, 2]
    samples["DOSAGE"] = [code_to_dosage[(packed[i // 4] >> (2 * (i % 4))) & 3] for i in range(len(samples))]
    return samples


def save_plot(fig, output):
    fig.tight_layout()
    fig.savefig(output, dpi=170, bbox_inches="tight")
    plt.close(fig)


def figures(cohort, trait, glm, pca, matched, bed, bim, fam, pca_out, manhattan_out, qq_out,
            genotype_out, gwas_out, summary_out, best_out):
    pcs = eigenvectors(pca)
    group = "Genotipos publicados" if cohort == "published" else "Cepas desde FASTQ"
    stats = pd.read_csv(glm, sep="\t").rename(columns={"#CHROM": "CHR", "ID": "SNP"})
    stats = stats.loc[stats.TEST.eq("ADD") & stats.P.between(0, 1)].copy()
    if stats.empty:
        raise ValueError("PLINK no produjo pruebas aditivas válidas")
    stats = stats.sort_values(["P", "CHR", "POS", "SNP"])
    n = len(stats)
    threshold = 0.05 / n
    stats["P_BONF"] = (stats.P * n).clip(upper=1)
    stats["SIGNIFICANT"] = stats.P.le(threshold)
    stats.to_csv(gwas_out, sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    ax.scatter(pcs.PC1, pcs.PC2, s=15, alpha=.65, color="#246d76")
    ax.set(xlabel="PC1", ylabel="PC2", title=f"PCA · {group} (n={len(pcs)})")
    save_plot(fig, pca_out)

    ordered = stats.sort_values(["CHR", "POS"]).copy()
    epsilon = np.nextafter(0., 1.)
    fig, ax = plt.subplots(figsize=(11, 4.3))
    offsets, labels = [], []
    offset = 0
    all_bim = pd.read_csv(bim, sep=r"\s+", header=None, usecols=[0, 3])
    if cohort == "published" and set(all_bim[0]) != set(range(1, 17)):
        raise ValueError("La matriz filtrada debe abarcar los 16 cromosomas")
    for chrom, label in enumerate(ROMAN, 1):
        markers = ordered.loc[ordered.CHR.eq(chrom)]
        positions = all_bim.loc[all_bim[0].eq(chrom), 3]
        width = max(int(positions.max()), 10000) if not positions.empty else 10000
        ax.scatter(markers.POS + offset, -np.log10(markers.P.clip(lower=epsilon)), s=5, alpha=.75,
                   color=("#246d76", "#608195")[chrom % 2], linewidths=0)
        offsets.append(offset + width / 2)
        labels.append(label)
        offset += width + 20000
    ax.axhline(-np.log10(threshold), color="#ac5227", ls="--", label="Bonferroni (α = 0.05)")
    ax.set(xticks=offsets, xticklabels=labels, xlabel="Cromosomas nucleares", ylabel="−log₁₀(p)",
           title=f"GWAS · {trait} · {group}")
    ax.legend(loc="upper right")
    save_plot(fig, manhattan_out)

    observed = -np.log10(np.sort(stats.P.clip(lower=epsilon)))
    expected = -np.log10((np.arange(n) + .5) / n)
    inflation = np.median(chi2.isf(stats.P.clip(lower=epsilon), 1)) / chi2.ppf(.5, 1)
    fig, ax = plt.subplots(figsize=(5.3, 4.5))
    ax.scatter(expected, observed, s=8, alpha=.65, color="#246d76")
    endpoint = max(expected.max(), observed.max())
    ax.plot([0, endpoint], [0, endpoint], "--", color="#ac5227")
    ax.set(xlabel="−log₁₀(p) esperado", ylabel="−log₁₀(p) observado", title=f"Q–Q · λGC = {inflation:.3f}")
    save_plot(fig, qq_out)

    best = stats.iloc[0]
    dosage = marker_dosage(bed, bim, fam, best.SNP, str(best.A1))
    joined = pd.read_csv(matched, sep="\t", dtype={"FID": str, "IID": str})
    joined = joined.merge(dosage, on=["FID", "IID"], validate="one_to_one").dropna(subset=["DOSAGE"])
    if len(joined) != best.OBS_CT:
        raise ValueError("La tabla de dosificación no coincide con el N de PLINK")
    joined[["FID", "IID", "GROWTH", "DOSAGE"]].to_csv(best_out, sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(6.5, 4.6))
    rng = np.random.default_rng(42)
    for value, split in joined.groupby("DOSAGE"):
        ax.boxplot([split.GROWTH], positions=[value], widths=.5, showfliers=False)
        ax.scatter(value + rng.uniform(-.14, .14, len(split)), split.GROWTH, s=12, color="#246d76", alpha=.4)
    ticks = [0, 1, 2]
    labels = [f"{x}\n(n={int(joined.DOSAGE.eq(x).sum())})" for x in ticks]
    ax.set(xticks=ticks, xticklabels=labels, xlim=(-.5, 2.5),
           xlabel=f"Copias del alelo evaluado {best.A1}", ylabel="Crecimiento relativo frente a YPD",
           title=f"{best.SNP} · {trait}")
    save_plot(fig, genotype_out)

    significant = int(stats.SIGNIFICANT.sum())
    effect = "aumenta" if best.BETA > 0 else "disminuye"
    text = (
        f"# Resultados · {group}\n\n"
        f"Se analizó **{trait}**. El GWAS incluyó **{len(pcs)} cepas** con datos integrados, "
        f"con **{n:,} pruebas válidas** en **{stats.CHR.nunique()} cromosomas**. "
        f"El umbral de Bonferroni fue **{threshold:.3g}** y **{significant} SNPs** lo alcanzaron.\n\n"
        f"El marcador con el menor valor p fue **{best.SNP}**, "
        f"en el cromosoma {ROMAN[int(best.CHR)-1]}:{best.POS:,} (p = {best.P:.3g}; "
        f"β = {best.BETA:.3g}; EE = {best.SE:.3g}; N = {best.OBS_CT}). "
        f"El crecimiento estimado {effect} por cada copia adicional del alelo evaluado {best.A1}, "
        f"manteniendo constantes los componentes principales. "
        "La figura por genotipo muestra valores observados sin ajustar.\n\n"
        f"El gráfico Q–Q dio λGC = {inflation:.3f}. Una desviación puede reflejar estructura residual, "
        "parentesco, señal poligénica o una combinación de estos factores. Los coeficientes son "
        "asociaciones estadísticas y requieren validación independiente. "
        + ("La cohorte de diez cepas tiene potencia muy limitada.\n" if cohort == "fastq" else
           "La matriz publicada usa códigos alélicos numéricos para el cálculo.\n")
    )
    Path(summary_out).write_text(text, encoding="utf-8")


def top_annotation(cohort, gwas, ref, gff_or_database, destination, *args):
    """Associate top markers by a validated REF/ALT key and retain mapping evidence."""
    raw = pd.read_csv(gwas, sep="\t", dtype={"A1": str}).head(10)
    if cohort == "fastq":
        annotation = pd.read_csv(args[0], sep="\t", dtype=str)
        joined = raw.merge(annotation, left_on="SNP", right_on="variant_id", how="left", validate="one_to_many")
        joined.to_csv(destination, sep="\t", index=False)
        return

    import tempfile
    from published_alleles import PublishedVariants, resolve_effect
    gvcf_url, bed, bim, fam, database = args
    dataset = PublishedVariants(gvcf_url)
    originals = dataset.lookup_many(list(zip(raw.CHR, raw.POS)))
    verified = []
    for row, original in zip(raw.itertuples(index=False), originals, strict=True):
        if not original:
            verified.append(dict(SNP=row.SNP, variant_id="", effect_base="", verified_samples=0, agreeing_samples=0,
                                 mapping_status="sin_SNP_bialelico_en_gVCF"))
            continue
        dosage = marker_dosage(bed, bim, fam, row.SNP, row.A1)
        effect, n, agreeing = resolve_effect(row, original, dataset.samples, dosage)
        key = f"{ROMAN[int(row.CHR)-1]}:{row.POS}:{original[3]}:{original[4]}"
        verified.append(dict(SNP=row.SNP, variant_id=key, effect_base=effect, verified_samples=n,
                             agreeing_samples=agreeing, mapping_status="validado"))
    mapped = pd.DataFrame(verified)
    hits = {}
    with tempfile.TemporaryDirectory() as work:
        query = Path(work) / "top.vcf"
        lines = ["##fileformat=VCFv4.2"]
        for line in Path(str(ref) + ".fai").read_text().splitlines():
            chrom, length, *_ = line.split("\t")
            lines.append(f"##contig=<ID={chrom},length={length}>")
        lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
        header_length = len(lines)
        for key in mapped.variant_id:
            if key:
                chrom, pos, ref_base, alt = key.split(":")
                lines.append(f"{chrom}\t{pos}\t{key}\t{ref_base}\t{alt}\t.\tPASS\t.")
        query.write_text("\n".join(lines) + "\n")
        if len(lines) > header_length:
            normalized = Path(work) / "reference_checked.vcf"
            subprocess.run(["bcftools", "norm", "-f", ref, "-c", "e", "-Ov", "-o", normalized, query],
                           check=True, text=True)
            annotated = subprocess.run(["snpEff", "-Xmx850m", "ann", "-noStats", "-c", gff_or_database,
                                        "-dataDir", str(Path(database).resolve()), "yeast_R64", normalized],
                                       check=True, stdout=subprocess.PIPE, text=True)
            for line in annotated.stdout.splitlines():
                if line.startswith("#"):
                    continue
                fields = line.split("\t")
                ann = next((x[4:] for x in fields[7].split(";") if x.startswith("ANN=")), "")
                consequences = [piece.split("|") for piece in ann.split(",") if piece]
                rank = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
                primary = [item for item in consequences if rank[item[2]] == min(rank[x[2]] for x in consequences)]
                hits[fields[2]] = (
                    ";".join(sorted({item[3] for item in primary if item[3]})),
                    ";".join(sorted({item[1] for item in primary})),
                    ";".join(sorted({item[2] for item in primary})),
                    ";".join(sorted({f"{item[3]}:{item[1]}:{item[2]}" for item in consequences})),
                )
    mapped[["gene", "consequence", "impact", "all_effects"]] = pd.DataFrame(
        [hits.get(key, ("", "", "", "")) for key in mapped.variant_id], index=mapped.index)
    raw.merge(mapped, on="SNP", validate="one_to_one").to_csv(destination, sep="\t", index=False)


if __name__ == "__main__":
    functions = (published_keep, figures, top_annotation)
    {function.__name__: function for function in functions}[sys.argv[1]](*sys.argv[2:])
