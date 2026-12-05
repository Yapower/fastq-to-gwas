rule manifest:
    input: pheno="data/phenotypes.tsv.gz", fam="data/population.fam", meta="data/isolate_metadata.xls"
    output: samples="results/metadata/samples.tsv", mapping="results/metadata/sample_id_mapping.tsv",
            trait="results/metadata/trait.txt"
    params: project=config["project"], n=N, trait=config["trait"]
    conda: "../envs/bio.yaml"
    shell: "python workflow/scripts/acquire.py manifest {params.project:q} {params.n} {params.trait:q} {input:q} {output:q}"

rule metadata:
    output: "data/isolate_metadata.xls"
    params: url=config["metadata_url"]
    conda: "../envs/bio.yaml"
    shell: "python workflow/scripts/acquire.py fetch {params.url:q} {output:q}"

rule reference:
    output: "data/reference.fa", "data/genes.gff3", "data/genes.gtf"
    params: fa=config["reference_url"], gff=config["gff_url"], gtf=config["gtf_url"]
    conda: "../envs/bio.yaml"
    shell: "python workflow/scripts/acquire.py reference {params.fa:q} {params.gff:q} {params.gtf:q} {output:q}"

rule index:
    input: "data/reference.fa"
    output: multiext("data/reference.fa", ".amb", ".ann", ".bwt", ".pac", ".sa", ".fai")
    conda: "../envs/bio.yaml"
    shell: "bwa index {input:q}; samtools faidx {input:q}"

rule download_reads:
    input: rules.manifest.output.samples
    output: temp("data/raw/{s}_1.fastq.gz"), temp("data/raw/{s}_2.fastq.gz")
    conda: "../envs/bio.yaml"
    params: pairs=config["read_pairs"], probe=config["max_probe_bytes"]
    resources: downloads=1, mem_mb=320
    shell: "python workflow/scripts/acquire.py reads {input:q} {wildcards.s} {params.pairs} {params.probe} {output:q}"

rule trim:
    input: "data/raw/{s}_1.fastq.gz", "data/raw/{s}_2.fastq.gz"
    output: temp("data/trim/{s}_1.fastq.gz"), temp("data/trim/{s}_2.fastq.gz"),
            ensure("results/qc/{s}.json", non_empty=True), ensure("results/qc/{s}.html", non_empty=True)
    threads: 4
    resources: mem_mb=1300
    log: "logs/fastp/{s}.log"
    conda: "../envs/bio.yaml"
    shell: "fastp -i {input[0]:q} -I {input[1]:q} -o {output[0]:q} -O {output[1]:q} -j {output[2]:q} -h {output[3]:q} -w {threads} -q 20 -l 50 --detect_adapter_for_pe --dont_eval_duplication > {log:q} 2>&1"

rule multiqc:
    input: manifest=rules.manifest.output.samples, qc=expand("results/qc/{s}.json", s=SLOTS)
    output: html=ensure("results/qc/multiqc_report.html", non_empty=True), table="results/qc/read_summary.tsv"
    conda: "../envs/bio.yaml"
    shell:
        "multiqc --module fastp {input.qc:q} -o results/qc --force; "
        "python workflow/scripts/variants.py qc_reads {input.manifest:q} {output.table:q} {input.qc:q}"

rule align:
    input: r1="data/trim/{s}_1.fastq.gz", r2="data/trim/{s}_2.fastq.gz", ref="data/reference.fa",
           idx=rules.index.output, manifest=rules.manifest.output.samples
    output: temp("results/alignment/{s}.names.bam")
    log: "logs/alignment/{s}.log"
    threads: 4
    resources: mem_mb=1650
    conda: "../envs/bio.yaml"
    shell:
        'rg=$(python workflow/scripts/acquire.py read_group {input.manifest:q} {wildcards.s}); '
        'bwa mem -t {threads} -R "$rg" {input.ref:q} {input.r1:q} {input.r2:q} 2> {log:q} '
        '| samtools sort -m 256M -n -o {output:q} -'

rule bam_processing:
    input: "results/alignment/{s}.names.bam"
    output: bam="results/alignment/{s}.bam", bai="results/alignment/{s}.bam.bai",
            flag="results/alignment/{s}.flagstat.txt", coverage="results/alignment/{s}.coverage.tsv"
    threads: 2
    resources: mem_mb=1400
    conda: "../envs/bio.yaml"
    shell:
        """
        work=$(mktemp -d)
        trap 'rm -rf "$work"' EXIT
        samtools fixmate -m {input:q} "$work/fix.bam"
        samtools sort -m 350M -@ {threads} -o "$work/pos.bam" "$work/fix.bam"
        samtools markdup "$work/pos.bam" {output.bam:q}
        samtools quickcheck {output.bam:q}
        samtools index {output.bam:q} {output.bai:q}
        samtools flagstat {output.bam:q} > {output.flag:q}
        samtools coverage --ff UNMAP,SECONDARY,QCFAIL,DUP {output.bam:q} > {output.coverage:q}
        """

rule joint_variant_calling:
    input: bam=expand("results/alignment/{s}.bam", s=SLOTS),
           bai=expand("results/alignment/{s}.bam.bai", s=SLOTS),
           coverage=expand("results/alignment/{s}.coverage.tsv", s=SLOTS),
           flag=expand("results/alignment/{s}.flagstat.txt", s=SLOTS),
           ref="data/reference.fa", fai="data/reference.fa.fai", manifest=rules.manifest.output.samples
    output: vcf="results/variants/variants.raw.vcf.gz", index="results/variants/variants.raw.vcf.gz.csi",
            qc="results/alignment/cohort_qc.tsv", samples="results/variants/vcf_samples.txt"
    params: mapped=config["min_mapped_percent"], depth=config["min_mean_depth"],
            breadth=config["min_chromosome_breadth"]
    log: "logs/variants/joint.log"
    resources: mem_mb=2800
    conda: "../envs/bio.yaml"
    shell:
        """
        exec 2> {log:q}
        python workflow/scripts/variants.py qc_bams {input.manifest:q} {output.qc:q} {params.mapped} {params.depth} {params.breadth} {input.coverage:q}
        bcftools mpileup -Ou -f {input.ref:q} -q 20 -Q 20 -a FORMAT/DP {input.bam:q} |
          bcftools call --ploidy 2 -mv -f GQ -Oz -o {output.vcf:q}
        bcftools index {output.vcf:q}
        bcftools query -l {output.vcf:q} > {output.samples:q}
        python workflow/scripts/variants.py validate_samples {input.manifest:q} {output.samples:q}
        """

rule filter_variants:
    input: vcf=rules.joint_variant_calling.output.vcf, ref="data/reference.fa", fai="data/reference.fa.fai"
    output: vcf="results/variants/variants.filtered.vcf.gz", index="results/variants/variants.filtered.vcf.gz.csi",
            stats="results/variants/filtering_statistics.tsv"
    conda: "../envs/bio.yaml"
    shell:
        """
        work=$(mktemp -d)
        trap 'rm -rf "$work"' EXIT
        bcftools norm -f {input.ref:q} -c e -d exact -Ob -o "$work/normalized.bcf" {input.vcf:q}
        bcftools view -i 'QUAL>=30' -Ob -o "$work/quality.bcf" "$work/normalized.bcf"
        bcftools view -m2 -M2 -v snps -Ob -o "$work/snps.bcf" "$work/quality.bcf"
        bcftools +setGT "$work/snps.bcf" -Ou -- -t q -n . -i 'FMT/DP<5 | FMT/DP="." | FMT/GQ<20 | FMT/GQ="."' |
          bcftools +fill-tags -Ou -- -t F_MISSING,AC,AN |
          bcftools view -i 'F_MISSING<=0.10 && AC>0 && AC<AN' -Ou |
          bcftools annotate --set-id '%CHROM:%POS:%REF:%FIRST_ALT' -Oz -o {output.vcf:q}
        bcftools index {output.vcf:q}
        python workflow/scripts/variants.py filter_counts {output.stats:q} {input.vcf:q} "$work/normalized.bcf" "$work/quality.bcf" "$work/snps.bcf" {output.vcf:q}
        """

rule snpeff_db:
    input: fa="data/reference.fa", gtf="data/genes.gtf"
    output: config="data/snpeff/snpEff.config", db="data/snpeff/yeast_R64/snpEffectPredictor.bin"
    resources: mem_mb=1200
    log: "logs/variants/snpeff_build.log"
    conda: "../envs/bio.yaml"
    shell:
        """
        cp {input.fa:q} data/snpeff/yeast_R64/sequences.fa
        cp {input.gtf:q} data/snpeff/yeast_R64/genes.gtf
        echo 'yeast_R64.genome : Saccharomyces cerevisiae S288C R64-1-1' > {output.config:q}
        snpEff -Xmx850m build -c {output.config:q} -dataDir "$PWD/data/snpeff" -gtf22 -noCheckCds -noCheckProtein yeast_R64 > {log:q} 2>&1
        """

rule annotate:
    input: vcf=rules.filter_variants.output.vcf, stats=rules.filter_variants.output.stats,
           config=rules.snpeff_db.output.config, db=rules.snpeff_db.output.db
    output: vcf="results/variants/variants.annotated.vcf.gz", index="results/variants/variants.annotated.vcf.gz.csi",
            html="results/variants/annotation_summary.html", table="results/variants/variant_annotations.tsv",
            filtering="figures/variant_filtering.png", consequences="figures/consequences.png"
    resources: mem_mb=1200
    log: "logs/variants/snpeff.log"
    conda: "../envs/bio.yaml"
    shell:
        """
        snpEff -Xmx850m ann -c {input.config:q} -dataDir "$PWD/data/snpeff" -s {output.html:q} yeast_R64 {input.vcf:q} 2> {log:q} |
          bcftools view -Oz -o {output.vcf:q}
        bcftools index {output.vcf:q}
        python workflow/scripts/variants.py annotations {output.vcf:q} {output.table:q} {input.stats:q} {output.filtering:q} {output.consequences:q}
        """
