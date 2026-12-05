"""Match phenotype and PC tables by validated sample identities."""
from pathlib import Path
import sys

import pandas as pd

from acquire import eligible_isolates, phenotypes


def fam_ids(fam):
    result = pd.read_csv(fam, sep=r"\s+", usecols=[0, 1], header=None, dtype=str, names=["FID", "IID"])
    if result.IID.duplicated().any():
        raise ValueError("IID duplicado en FAM")
    return result


def eigenvectors(path):
    result = pd.read_csv(path, sep=r"\s+", dtype={"#FID": str, "#IID": str, "IID": str, "FID": str})
    result = result.rename(columns={"#FID": "FID", "#IID": "IID"})
    if "FID" not in result:
        result["FID"] = "0"
    if result.IID.duplicated().any():
        raise ValueError("IID duplicado en PCA")
    return result


def match(cohort, trait, source_ids, fam, metadata, pheno, pca,
          pheno_out, covar_out, matched_out, excluded_out, audit_out, mapping=None):
    genotypes = fam_ids(fam)
    vectors = eigenvectors(pca)
    if set(map(tuple, vectors[["FID", "IID"]].to_numpy())) != set(map(tuple, genotypes.to_numpy())):
        raise ValueError("Los identificadores del PCA y del FAM filtrado no coinciden")
    covariates = [column for column in vectors if column.startswith("PC")]
    if cohort == "published":
        original = fam_ids(source_ids).rename(columns={"FID": "SOURCE_FID"})
        eligible = set(eligible_isolates(metadata).canonical_id)
        mapping_table = original[["IID"]].assign(phenotype_id=original.IID)
    else:
        original = pd.DataFrame({"IID": Path(source_ids).read_text().splitlines()})
        mapping_table = pd.read_csv(mapping, sep="\t", dtype=str).rename(columns={"canonical_id": "IID"})
        if set(original.IID) != set(mapping_table.IID):
            raise ValueError("Las muestras del VCF no coinciden con la tabla de correspondencias")
        eligible = set(mapping_table.IID)
    if mapping_table.phenotype_id.duplicated().any():
        raise ValueError("Identificador fenotípico asociado a múltiples muestras")

    traits = phenotypes(pheno)[trait].rename("GROWTH").rename_axis("phenotype_id").reset_index()
    audit = original.merge(mapping_table[["IID", "phenotype_id"]], on="IID", validate="one_to_one")
    audit = audit.merge(traits, on="phenotype_id", how="left", validate="one_to_one")
    audit = audit.merge(vectors, on="IID", how="left", validate="one_to_one")
    audit["status"] = "incluida"
    audit.loc[audit.IID.isin(eligible) & audit.FID.isna(), "status"] = "filtrado_genotipico"
    audit.loc[audit.GROWTH.isna(), "status"] = "fenotipo_ausente"
    audit.loc[~audit.IID.isin(eligible), "status"] = "fuera_cohorte_diploide_euploide"
    included = audit.loc[audit.status.eq("incluida")].copy()
    if len(included) <= len(covariates) + 2 or included.GROWTH.nunique() < 3:
        raise ValueError("Muestras insuficientes o fenotipo sin variación para la regresión")
    if included[covariates].isna().any().any():
        raise ValueError("Covariables PCA incompletas")
    included[["FID", "IID", "GROWTH"]].rename(columns={"FID": "#FID"}).to_csv(pheno_out, sep="\t", index=False)
    included[["FID", "IID", *covariates]].rename(columns={"FID": "#FID"}).to_csv(covar_out, sep="\t", index=False)
    included.to_csv(matched_out, sep="\t", index=False)
    audit.loc[~audit.status.eq("incluida")].to_csv(excluded_out, sep="\t", index=False)
    audit.to_csv(audit_out, sep="\t", index=False)


if __name__ == "__main__":
    match(*sys.argv[1:])
