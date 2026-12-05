CHROM_ARGS = "--chr-set 16 no-xy no-y no-mt --chr 1-16"

rule published_data:
    output: "data/population.bed", "data/population.bim", "data/population.fam"
    params: base=config["base_url"]
    conda: "../envs/bio.yaml"
    shell: "python workflow/scripts/acquire.py genotypes {params.base:q} {output:q}"

rule phenotype_data:
    output: "data/phenotypes.tsv.gz"
    params: base=config["base_url"]
    conda: "../envs/bio.yaml"
    shell: "python workflow/scripts/acquire.py phenotype_file {params.base:q} {output:q}"

rule published_qc:
    input: rules.published_data.output, meta="data/isolate_metadata.xls", pheno="data/phenotypes.tsv.gz"
    output: multiext("results/published/clean", ".bed", ".bim", ".fam")
    params: chrom=CHROM_ARGS, trait=config["trait"], prefix="results/published/clean"
    threads: 4
    conda: "../envs/bio.yaml"
    shell:
        """
        python workflow/scripts/population.py published_keep {input[2]:q} {input.meta:q} {input.pheno:q} {params.trait:q} results/published/eligible.tsv
        plink2 --bfile data/population {params.chrom} --keep results/published/eligible.tsv --maf 0.05 --mac 5 --geno 0.10 --mind 0.10 --make-bed --threads {threads} --out {params.prefix:q}
        """

rule fastq_qc:
    input: vcf=rules.filter_variants.output.vcf
    output: multiext("results/fastq/clean", ".bed", ".bim", ".fam")
    params: chrom=CHROM_ARGS, prefix="results/fastq/clean"
    threads: 4
    conda: "../envs/bio.yaml"
    shell:
        """
        bcftools annotate --rename-chrs config/chromosomes.tsv -Oz -o results/fastq/numeric.vcf.gz {input.vcf:q}
        plink2 --vcf results/fastq/numeric.vcf.gz {params.chrom} --snps-only just-acgt --maf 0.05 --mac 2 --geno 0.10 --mind 0.10 --make-bed --threads {threads} --out {params.prefix:q}
        """

rule pca:
    input: multiext("results/{cohort}/clean", ".bed", ".bim", ".fam")
    output: "results/{cohort}/pca.eigenvec", "results/{cohort}/pca.eigenval"
    params: chrom=CHROM_ARGS, prefix="results/{cohort}/clean", pca="results/{cohort}/pca",
            components=lambda wc: 3 if wc.cohort == "published" else 2
    threads: 4
    conda: "../envs/bio.yaml"
    shell:
        """
        plink2 --bfile {params.prefix:q} {params.chrom} --freq --threads {threads} --out {params.pca:q}
        plink2 --bfile {params.prefix:q} {params.chrom} --read-freq {params.pca:q}.afreq --indep-pairwise 50 5 0.2 --bad-ld --threads {threads} --out {params.pca:q}
        plink2 --bfile {params.prefix:q} {params.chrom} --read-freq {params.pca:q}.afreq --extract {params.pca:q}.prune.in --pca {params.components} --threads {threads} --out {params.pca:q}
        """

rule match_samples:
    input: all_fam=lambda wc: "data/population.fam" if wc.cohort == "published" else "results/variants/vcf_samples.txt",
           fam="results/{cohort}/clean.fam", meta="data/isolate_metadata.xls", pheno="data/phenotypes.tsv.gz",
           pca="results/{cohort}/pca.eigenvec",
           mapping=lambda wc: [] if wc.cohort == "published" else "results/metadata/sample_id_mapping.tsv"
    output: pheno="results/{cohort}/phenotypes.plink.tsv", covar="results/{cohort}/covariates.plink.tsv",
            matched="results/{cohort}/matched_samples.tsv", excluded="results/{cohort}/excluded_samples.tsv",
            audit="results/{cohort}/sample_matching_report.tsv"
    params: trait=config["trait"]
    conda: "../envs/bio.yaml"
    shell:
        "python workflow/scripts/match_samples.py {wildcards.cohort} {params.trait:q} {input.all_fam:q} {input.fam:q} {input.meta:q} {input.pheno:q} {input.pca:q} {output:q} {input.mapping:q}"

rule gwas:
    input: gen=multiext("results/{cohort}/clean", ".bed", ".bim", ".fam"),
           pheno=rules.match_samples.output.pheno, covar=rules.match_samples.output.covar
    output: "results/{cohort}/gwas.GROWTH.glm.linear"
    params: chrom=CHROM_ARGS, prefix="results/{cohort}/clean", out="results/{cohort}/gwas"
    threads: 4
    conda: "../envs/bio.yaml"
    shell:
        "plink2 --bfile {params.prefix:q} {params.chrom} --pheno {input.pheno:q} --pheno-name GROWTH --covar {input.covar:q} --covar-variance-standardize --glm hide-covar --threads {threads} --out {params.out:q}"

rule plots:
    input: gwas=rules.gwas.output, pca="results/{cohort}/pca.eigenvec",
           matched=rules.match_samples.output.matched, genotype=multiext("results/{cohort}/clean", ".bed", ".bim", ".fam")
    output: pca="figures/{cohort}/pca.png", man="figures/{cohort}/manhattan.png",
            qq="figures/{cohort}/qq.png", geno="figures/{cohort}/genotype_phenotype.png",
            table="results/{cohort}/gwas.tsv", summary="results/{cohort}/interpretacion.md",
            best="results/{cohort}/top_genotype.tsv"
    params: trait=config["trait"]
    conda: "../envs/bio.yaml"
    shell:
        "python workflow/scripts/population.py figures {wildcards.cohort} {params.trait:q} {input.gwas:q} {input.pca:q} {input.matched:q} {input.genotype:q} {output:q}"

rule published_top_annotation:
    input: table="results/published/gwas.tsv", ref="data/reference.fa", fai="data/reference.fa.fai",
           config=rules.snpeff_db.output.config, db=rules.snpeff_db.output.db,
           gen=multiext("results/published/clean", ".bed", ".bim", ".fam")
    output: "results/published/top10_annotations.tsv"
    params: url=config["base_url"] + "/1011Matrix.gvcf.gz", dbdir="data/snpeff"
    conda: "../envs/bio.yaml"
    shell: "python workflow/scripts/population.py top_annotation published {input.table:q} {input.ref:q} {input.config:q} {output:q} {params.url:q} {input.gen:q} {params.dbdir:q}"

rule fastq_top_annotation:
    input: table="results/fastq/gwas.tsv", raw_annotations="results/variants/variant_annotations.tsv"
    output: "results/fastq/top10_annotations.tsv"
    conda: "../envs/bio.yaml"
    shell: "python workflow/scripts/population.py top_annotation fastq {input.table:q} . . {output:q} {input.raw_annotations:q}"
