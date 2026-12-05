# From FASTQ to GWAS · 1002 Yeast Genomes

Pipeline de Snakemake para estudiar la asociación entre variantes genéticas y el crecimiento de *Saccharomyces cerevisiae* con 1.5 M de NaCl. Procesa los **16 cromosomas nucleares** de la referencia S288C R64-1-1 y usa las lecturas, los fenotipos y los genotipos publicados por Peter et al. (2018).

| Análisis | Datos de entrada | Objetivo |
| --- | --- | --- |
| FASTQ | 10 cepas diploides euploides de ENA, con fenotipo disponible | Llamado conjunto, anotación y GWAS exploratorio |
| Poblacional | Matriz publicada de 1,011 aislados | GWAS principal en cepas diploides euploides con fenotipo |

Los dos GWAS se ejecutan por separado con el mismo fenotipo, `YPDNACL15M`. Los valores son cocientes de crecimiento respecto de YPD.

## Instalación y ejecución

Para procesar los FASTQ completos se requiere Linux o WSL2 con Miniforge y acceso a ENA, Ensembl, Springer, al servidor de 1002 Yeast Genomes y a Conda. Usar 4–8 núcleos, 8–16 GB de RAM y aproximadamente 60 GB libres. El volumen de lecturas sin procesar en el manifiesto es de 23.3 GB. Snakemake conserva los BAM y retira los FASTQ intermedios después de usarlos.

```bash
conda env create -f environment.yml
conda activate yeast-workflow
conda config --set channel_priority strict
snakemake --cores 8 --dry-run all
snakemake --use-conda --cores 8 --resources downloads=2 mem_mb=6000 --rerun-incomplete all
```

Para probar con dos cepas, usar una copia de trabajo independiente. El objetivo `day1` termina en los BAM y los reportes.

```bash
snakemake --use-conda --cores 4 --resources downloads=2 mem_mb=4500 --config n_raw_samples=2 read_pairs=1000000 -- day1
```

El perfil acotado usa el primer millón de pares auténticos por corrida. El objetivo `published` ejecuta exclusivamente el análisis poblacional.

```bash
snakemake --use-conda --cores 8 --resources downloads=4 mem_mb=6000 --rerun-incomplete --config read_pairs=1000000 -- all
snakemake --use-conda --cores 4 --rerun-incomplete published
```

El perfil acotado comprueba correspondencia de pares por identificador y obtiene rangos comprimidos de los FASTQ públicos. Con `read_pairs: 0` se descargan los FASTQ completos y se valida el MD5 de ENA. Cambiar de perfil provoca el reprocesamiento de los FASTQ en Snakemake. Las reglas, umbrales y fuentes se configuran en `config/config.yaml`. GitHub Actions también ofrece los tres perfiles de ejecución desde **Actions → 1002 Yeast Genomes → Run workflow**.

## DAG acumulados

| Etapa | Diagrama | Salida |
| --- | --- | --- |
| 1 | [DAG de adquisición, QC y alineamiento](docs/dag_day1.svg) | Dos cepas de prueba |
| 2 | [DAG de llamado conjunto y SnpEff](docs/dag_day2.svg) | VCF multimuestreo de diez cepas |
| 3 | [DAG integrado de ambas ramas](docs/dag_day3.svg) | Flujos de las dos cohortes, agrupados por regla |

```bash
set -o pipefail
snakemake --forceall --dag --config n_raw_samples=2 -- day1 | dot -Tsvg > docs/dag_day1.svg
snakemake --forceall --dag day2 | dot -Tsvg > docs/dag_day2.svg
snakemake --forceall --rulegraph all | dot -Tsvg > docs/dag_day3.svg
```

## Metodología

1. **Identidad de muestras.** La Tabla S1 define el identificador canónico y la ploidía; cada corrida empata por coincidencia exacta con un nombre canónico o alias del aislado. Se conserva únicamente una corrida paired-end por cepa y se exige que la cepa figure en la matriz publicada y tenga fenotipo válido. Las corridas elegibles se ordenan por tamaño y acceso ENA. El [manifiesto](evidence/metadata/samples.tsv) conserva direcciones y MD5. La [tabla de correspondencias](evidence/metadata/sample_id_mapping.tsv) documenta la unión. Las [huellas SHA-256](evidence/metadata/source_checksums.tsv) identifican las versiones de las entradas usadas.
2. **Calidad y alineamiento.** fastp aplica Q20, longitud mínima 50 nt y recorte de adaptadores en pares. MultiQC resume fastp. BWA-MEM asigna `ID` de corrida, `SM` canónico y `PL:ILLUMINA`. SAMtools ordena, marca duplicados, indexa y calcula métricas por cromosoma. El llamado exige al menos 70% de mapeo, profundidad media de 5× y 50% de bases cubiertas en cada cromosoma.
3. **Llamado conjunto.** BCFtools genera un VCF diploide con todos los BAM, verifica los IDs y normaliza con el FASTA. Conserva SNPs bialélicos con QUAL ≥ 30, marca como faltantes los genotipos con DP < 5 o GQ < 20, elimina sitios monomórficos tras el enmascaramiento y exige ≤ 10% de genotipos faltantes. SnpEff anota consecuencias con el GTF de la misma versión de Ensembl. El flujo conserva también el GFF3 y comprueba que ambos coincidan con los 16 cromosomas de referencia.
4. **PCA y GWAS.** Se excluyen marcadores ajenos a los 16 cromosomas, incluidos los CNV codificados aparte. PLINK 2 aplica MAF ≥ 0.05 y ≤ 10% de datos faltantes por muestra y marcador. El MAC mínimo es 5 para la cohorte principal y 2 para la exploratoria. Para el PCA se aplica poda por desequilibrio de ligamiento (50 SNP, paso de 5, r² 0.2). El modelo lineal aditivo usa tres PCs en la población y dos en FASTQ. Pandas valida la unicidad de IDs y reporta las inclusiones y exclusiones por cohorte.
5. **Resultados.** Se aplica Bonferroni a las pruebas aditivas válidas. Los diez SNPs destacados se enlazan a consecuencias por cromosoma, posición y alelos. La matriz publicada utiliza códigos 1/2; para traducir el alelo de efecto se comparan dosificaciones del BED con genotipos del gVCF original y se verifica REF contra S288C antes de anotar.

## Resultados e interpretación

Se conservaron **608 cepas y 76,484 SNPs** para el GWAS poblacional. **1,286 SNPs** alcanzaron el umbral de Bonferroni (6.54 × 10⁻⁷). El marcador principal fue **rs19243 (V:85771:T:C)**, con p = 7.31 × 10⁻²⁶, β = −0.0629 y EE = 0.00571. El código alélico de PLINK se verificó con los genotipos originales de las 608 cepas y corresponde a **C**. En el modelo, cada copia adicional de C se asoció con un descenso de 0.0629 unidades del crecimiento relativo.

El PCA muestra grupos compactos en ambos extremos de PC1 y varios grupos separados por PC2, lo que indica estructura genética en la cohorte. El Q–Q dio **λGC = 3.285**. La desviación amplia indica que los valores p requieren una interpretación cautelosa. Tres PCs capturan parte de la estructura poblacional, pero puede persistir confusión por parentesco y estratificación. Los 1,286 SNPs representan pruebas individuales, por lo que sitios correlacionados pueden reflejar una misma señal. El diseño no prueba causalidad. El análisis de diez cepas tiene baja potencia y es exploratorio.

### Variantes priorizadas

| Marcador | Consecuencia predicha | Lectura biológica |
| --- | --- | --- |
| rs19243 | Missense en YEL034C-A y sinónima en HYP2 | YEL034C-A es un ORF dudoso que se superpone con HYP2, que codifica el factor eIF5A. La señal merece evaluarse en la región completa. |
| rs81982 | Missense en RGC1 | Rgc1 regula el canal Fps1 de glicerol. Su función aporta una hipótesis específica para la respuesta a cambios de osmolaridad. |
| rs69640 | Missense en IRA2 | Ira2 regula la actividad de Ras. La asociación podría relacionarse con la respuesta de crecimiento al estrés. |

La [tabla de los diez SNPs prioritarios](evidence/published/top10_annotations.tsv) incluye el alelo de efecto, el tamaño de muestra, el efecto y las consecuencias de SnpEff. La [tabla completa](evidence/published/gwas.tsv.gz) y la [auditoría de muestras](evidence/published/sample_matching_report.tsv) conservan los datos de respaldo. [SGD sobre YEL034C-A y HYP2](https://wiki.yeastgenome.org/index.php/YEL034C-A) · [RGC1 y Fps1](https://doi.org/10.1371/journal.pgen.1000738) · [SGD sobre Ras e Ira2](https://wiki.yeastgenome.org/images/e/e8/Issel-Tarver_2002_PMID_12073322.pdf#page=13)

| PCA | Manhattan |
| --- | --- |
| ![PCA de la cohorte publicada](evidence/published/pca.png) | ![Manhattan de los 16 cromosomas](evidence/published/manhattan.png) |

| Q–Q | Genotipo y fenotipo |
| --- | --- |
| ![Q–Q de la cohorte publicada](evidence/published/qq.png) | ![Crecimiento por genotipo](evidence/published/genotype_phenotype.png) |

### Procesamiento de lecturas reales

La corrida documentada usó **1,000,000 de pares de lecturas por cepa**. fastp retuvo **19,473,678 de 20,000,000 lecturas (97.37%)**. Las diez cepas pasaron los umbrales de alineamiento. El porcentaje mapeado fue de 82.65% a 98.62%, la profundidad media de 11.75× a 15.99× y el menor porcentaje de bases cubiertas en un cromosoma fue 75.55%.

El llamado conjunto produjo **220,062 variantes**. Los filtros de calidad y genotipo dejaron **145,759 SNPs bialélicos**, anotados con SnpEff. El GWAS exploratorio evaluó **106,425 SNPs**. Ninguno alcanzó el umbral de Bonferroni (4.70 × 10⁻⁷). El menor valor p fue 4.09 × 10⁻⁴ en **IV:1104782:A:G** (9 cepas con genotipo utilizable en ese sitio). Con diez cepas y más de cien mil comparaciones, la potencia para identificar efectos es limitada.

| Retención de variantes | Consecuencias funcionales |
| --- | --- |
| ![Variantes por etapa del filtrado](evidence/variants/variant_filtering.png) | ![Consecuencias funcionales de SnpEff](evidence/variants/consequences.png) |

Las figuras adicionales de la rama exploratoria están disponibles como [PCA](evidence/fastq/pca.png), [Manhattan](evidence/fastq/manhattan.png), [Q–Q](evidence/fastq/qq.png) y [crecimiento por genotipo](evidence/fastq/genotype_phenotype.png).

- [VCF filtrado](evidence/variants/variants.filtered.vcf.gz), [VCF anotado](evidence/variants/variants.annotated.vcf.gz) y [reporte SnpEff](evidence/variants/annotation_summary.html)
- [Tabla GWAS exploratoria](evidence/fastq/gwas.tsv.gz), [auditoría de muestras](evidence/fastq/sample_matching_report.tsv) y [SNPs prioritarios](evidence/fastq/top10_annotations.tsv)
- [Resumen de fastp](evidence/qc/read_summary.tsv) y [reporte MultiQC](evidence/qc/multiqc_report.html)
- [Cobertura y mapeo por cepa](evidence/alignment/cohort_qc.tsv) y [grupos de lectura BAM validados](evidence/alignment/read_groups.tsv)

Las carpetas `results/` y `figures/` se generan en cada corrida. `evidence/` conserva los productos de la corrida documentada, incluyendo la tabla de GWAS y la auditoría de correspondencia. La revisión académica puede seguir los IDs desde el manifiesto hasta las muestras del VCF y las tablas de PLINK. El [perfil de ejecución](evidence/metadata/run_profile.tsv) registra los parámetros y las versiones. El procesamiento de los diez FASTQ completos queda disponible con `read_pairs: 0`.

## Publicar la entrega

Crea un repositorio vacío en GitHub y ejecuta estos comandos en la carpeta extraída. Da acceso al docente si el repositorio es privado. En Classroom, adjunta el enlace a la raíz del repositorio y presiona **Entregar**.

```bash
git init -b main
git add .
git commit -m "Entrega del pipeline 1002 Yeast Genomes"
git remote add origin https://github.com/USUARIO/fastq-to-gwas.git
git push -u origin main
```

## Fuentes

- [Peter et al. (2018), *Genome evolution across 1,011 Saccharomyces cerevisiae isolates*](https://doi.org/10.1038/s41586-018-0030-5)
- [ENA ERP014555](https://www.ebi.ac.uk/ena/browser/view/ERP014555) y [archivos publicados de 1002 Yeast Genomes](http://1002genomes.u-strasbg.fr/files/)
- [S288C R64, GCF_000146045.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/) y [Ensembl release 105](https://ftp.ensembl.org/pub/release-105/)
- [Guía del proyecto reducido](https://chatgpt.com/share/6b13227c-0a34-83e8-95cf-77fc5fa04ca6)
