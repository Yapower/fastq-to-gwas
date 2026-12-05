configfile: "config/config.yaml"

N = int(config["n_raw_samples"])
SLOTS = range(N)
COHORTS = ["published", "fastq"]
PLOTS = ["pca", "manhattan", "qq", "genotype_phenotype"]
DAY1 = ["results/qc/multiqc_report.html", "results/qc/read_summary.tsv",
        "results/metadata/samples.tsv", "results/metadata/sample_id_mapping.tsv",
        *expand("results/alignment/{s}.{ext}", s=SLOTS, ext=["flagstat.txt", "coverage.tsv"])]
DAY2 = ["results/variants/variants.annotated.vcf.gz", "results/variants/variants.annotated.vcf.gz.csi",
        "results/variants/variant_annotations.tsv", "results/variants/annotation_summary.html",
        "figures/variant_filtering.png", "figures/consequences.png"]

rule all:
    input:
        DAY1, DAY2,
        expand("figures/{cohort}/{plot}.png", cohort=COHORTS, plot=PLOTS),
        expand("results/{cohort}/interpretacion.md", cohort=COHORTS),
        expand("results/{cohort}/top10_annotations.tsv", cohort=COHORTS),

rule day1:
    input: DAY1

rule day2:
    input: DAY1, DAY2

rule published:
    input:
        expand("figures/published/{plot}.png", plot=PLOTS),
        "results/published/interpretacion.md", "results/published/top10_annotations.tsv"

wildcard_constraints:
    s="[0-9]+",
    cohort="published|fastq",

include: "workflow/rules/raw.smk"
include: "workflow/rules/population.smk"
