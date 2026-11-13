import os
import io
import json
import subprocess
import re
import zipfile
import requests
import pandas as pd
import pandas_gbq
import numpy as np
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

def run_phewas(
    X,
    cases_by_pheno,
    phenotype_counts,
    min_cases=20
):
    
    n = len(X)
    results = []

    for i, (phenotype, case_idx) in enumerate(
        cases_by_pheno.items(), 1
    ):

        n_cases = len(case_idx)
        n_controls = n - n_cases

        # -----------------------------------------
        # Rare phenotype
        # -----------------------------------------
        if n_cases < min_cases:

            results.append({
                'phenotype': phenotype,
                'n_cases': n_cases,
                'n_controls': n_controls,
                'beta': np.nan,
                'se': np.nan,
                'OR': np.nan,
                'OR_lower': np.nan,
                'OR_upper': np.nan,
                'p_value': np.nan,
                'status': 'too_few_cases'
            })

            continue

        # -----------------------------------------
        # Create phenotype vector
        # -----------------------------------------
        y = np.zeros(n, dtype=np.int8)
        y[case_idx] = 1

        # -----------------------------------------
        # Logistic regression
        # -----------------------------------------
        try:

            model = sm.Logit(y, X)
            fit = model.fit(
                disp=False,
                maxiter=100
            )

            beta = fit.params['SCOREscaled']
            se = fit.bse['SCOREscaled']
            p = fit.pvalues['SCOREscaled']

            results.append({
                'phenotype': phenotype,
                'n_cases': n_cases,
                'n_controls': n_controls,
                'beta': beta,
                'se': se,
                'OR': np.exp(beta),
                'OR_lower': np.exp(beta - 1.96 * se),
                'OR_upper': np.exp(beta + 1.96 * se),
                'p_value': p,
                'status': 'tested'
            })

        except Exception as e:

            results.append({
                'phenotype': phenotype,
                'n_cases': n_cases,
                'n_controls': n_controls,
                'beta': np.nan,
                'se': np.nan,
                'OR': np.nan,
                'OR_lower': np.nan,
                'OR_upper': np.nan,
                'p_value': np.nan,
                'status': 'regression_failed'
            })

        if i % 500 == 0:
            print(f"Processed {i:,} phenotypes")

    return pd.DataFrame(results)

# set environment variables
project_id = os.environ.get("GOOGLE_CLOUD_PROJECT")
workspace_cdr = os.environ.get("WORKSPACE_CDR")
print(f"Cloud project : {project_id}")
print(f"Workspace CDR : {workspace_cdr}")

# get phecode map ("https://phewascatalog.org/phewas/_w_3494271dba2742b1a77cfc7926d714b9/data/Phecode_map_v1_2_icd9_icd10cm.csv.zip")
df_phecode_map = pd.read_csv("Phecode_map_v1_2_icd9_icd10cm.csv.gz", dtype=str)
print(f"Relations ICD ? PheCode : {len(df_phecode_map):,}")

df_phecode_map["ICD"] = (
    df_phecode_map["ICD"]
    .str.upper()
)

df_phecode_map["vocabulary_id"] = (
    df_phecode_map["Flag"]
    .map({
        "9": "ICD9CM",
        "10": "ICD10CM"
    })
)

display(
    df_phecode_map[
        "vocabulary_id"
    ]
    .value_counts()
    .rename_axis("vocabulary_id")
    .reset_index(name="n")
)

# get cohorts by ancestry
df = pd.read_csv("/home/jupyter/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv", sep='\t')
subsets = {
    ancestry: group
    for ancestry, group in df.groupby("ancestry_pred_other")
}
subsets["eur"].info()
subsets.keys()

# get cohort
cohort_ids = subsets["eur"]["research_id"]
cohort_ids

cohort_ids_sql1 = ", ".join(f"'{x}'" for x in cohort_ids[0:80000])

query_person1 = f"""
SELECT
    person_id,
    birth_datetime,
    sex_at_birth_concept_id
FROM `{workspace_cdr}.person`
WHERE CAST(person_id AS STRING) IN ({cohort_ids_sql1})
"""

df_person1 = pandas_gbq.read_gbq(
    query_person1,
    project_id=project_id
)

cohort_ids_sql2 = ", ".join(f"'{x}'" for x in cohort_ids[80000:160000])

query_person2 = f"""
SELECT
    person_id,
    birth_datetime,
    sex_at_birth_concept_id
FROM `{workspace_cdr}.person`
WHERE CAST(person_id AS STRING) IN ({cohort_ids_sql2})
"""

df_person2 = pandas_gbq.read_gbq(
    query_person2,
    project_id=project_id
)

cohort_ids_sql3 = ", ".join(f"'{x}'" for x in cohort_ids[160000:240000])

query_person3 = f"""
SELECT
    person_id,
    birth_datetime,
    sex_at_birth_concept_id
FROM `{workspace_cdr}.person`
WHERE CAST(person_id AS STRING) IN ({cohort_ids_sql3})
"""

df_person3 = pandas_gbq.read_gbq(
    query_person3,
    project_id=project_id
)

cohort_ids_sql4 = ", ".join(f"'{x}'" for x in cohort_ids[240000:320000])

query_person4 = f"""
SELECT
    person_id,
    birth_datetime,
    sex_at_birth_concept_id
FROM `{workspace_cdr}.person`
WHERE CAST(person_id AS STRING) IN ({cohort_ids_sql4})
"""

df_person4 = pandas_gbq.read_gbq(
    query_person4,
    project_id=project_id
)

# concat all parts of the person dataframe
df_person = pd.concat([df_person1, df_person2, df_person3, df_person4], axis=0, join='outer', ignore_index=True)
df_person.info()

# compute age from birth_datetime
# Date de référence : date actuelle du dataset
# On utilise l'âge calculé à partir de la date de naissance.
from datetime import datetime, timezone
reference_date = pd.Timestamp("2026-09-01", tz="UTC")
df_person["age"] = (reference_date - df_person["birth_datetime"]).dt.days / 365.25
df_person["age"] = df_person["age"].round(2)
display(df_person["age"].describe())

df_person.to_csv(f"df_person_eur.tsv.gz", sep="\t", index=False, compression="gzip")

# get ICD codes
# IMPORTANT:
#   condition_source_concept_id ? concept ICD réellement utilisé dans la source
#   condition_concept_id ? concept standardisé OMOP
query_diagnosis1 = f"""
SELECT DISTINCT
    CAST(co.person_id AS STRING) AS person_id,
    UPPER(
        CAST(source_concept.concept_code AS STRING)
    ) AS icd_code,
    source_concept.vocabulary_id,
    co.condition_start_date
FROM `{workspace_cdr}.condition_occurrence` AS co
INNER JOIN `{workspace_cdr}.concept` AS source_concept
    ON co.condition_source_concept_id
       = source_concept.concept_id
WHERE CAST(co.person_id AS STRING) IN (
    {cohort_ids_sql1}
)
AND source_concept.vocabulary_id IN (
    'ICD9CM',
    'ICD10CM'
)
AND source_concept.concept_code IS NOT NULL
"""

df_diagnoses1 = pandas_gbq.read_gbq(
    query_diagnosis1,
    project_id=project_id,
    dialect="standard"
)

# get ICD codes
# IMPORTANT:
#   condition_source_concept_id ? concept ICD réellement utilisé dans la source
#   condition_concept_id ? concept standardisé OMOP
query_diagnosis2 = f"""
SELECT DISTINCT
    CAST(co.person_id AS STRING) AS person_id,
    UPPER(
        CAST(source_concept.concept_code AS STRING)
    ) AS icd_code,
    source_concept.vocabulary_id,
    co.condition_start_date
FROM `{workspace_cdr}.condition_occurrence` AS co
INNER JOIN `{workspace_cdr}.concept` AS source_concept
    ON co.condition_source_concept_id
       = source_concept.concept_id
WHERE CAST(co.person_id AS STRING) IN (
    {cohort_ids_sql2}
)
AND source_concept.vocabulary_id IN (
    'ICD9CM',
    'ICD10CM'
)
AND source_concept.concept_code IS NOT NULL
"""

df_diagnoses2 = pandas_gbq.read_gbq(
    query_diagnosis2,
    project_id=project_id,
    dialect="standard"
)

# get ICD codes
# IMPORTANT:
#   condition_source_concept_id ? concept ICD réellement utilisé dans la source
#   condition_concept_id ? concept standardisé OMOP
query_diagnosis3 = f"""
SELECT DISTINCT
    CAST(co.person_id AS STRING) AS person_id,
    UPPER(
        CAST(source_concept.concept_code AS STRING)
    ) AS icd_code,
    source_concept.vocabulary_id,
    co.condition_start_date
FROM `{workspace_cdr}.condition_occurrence` AS co
INNER JOIN `{workspace_cdr}.concept` AS source_concept
    ON co.condition_source_concept_id
       = source_concept.concept_id
WHERE CAST(co.person_id AS STRING) IN (
    {cohort_ids_sql3}
)
AND source_concept.vocabulary_id IN (
    'ICD9CM',
    'ICD10CM'
)
AND source_concept.concept_code IS NOT NULL
"""

df_diagnoses3 = pandas_gbq.read_gbq(
    query_diagnosis3,
    project_id=project_id,
    dialect="standard"
)

# get ICD codes
# IMPORTANT:
#   condition_source_concept_id ? concept ICD réellement utilisé dans la source
#   condition_concept_id ? concept standardisé OMOP
query_diagnosis4 = f"""
SELECT DISTINCT
    CAST(co.person_id AS STRING) AS person_id,
    UPPER(
        CAST(source_concept.concept_code AS STRING)
    ) AS icd_code,
    source_concept.vocabulary_id,
    co.condition_start_date
FROM `{workspace_cdr}.condition_occurrence` AS co
INNER JOIN `{workspace_cdr}.concept` AS source_concept
    ON co.condition_source_concept_id
       = source_concept.concept_id
WHERE CAST(co.person_id AS STRING) IN (
    {cohort_ids_sql4}
)
AND source_concept.vocabulary_id IN (
    'ICD9CM',
    'ICD10CM'
)
AND source_concept.concept_code IS NOT NULL
"""

df_diagnoses4 = pandas_gbq.read_gbq(
    query_diagnosis4,
    project_id=project_id,
    dialect="standard"
)

# concat all parts of the diagnoses dataframe
df_diagnoses = pd.concat([df_diagnoses1, df_diagnoses2, df_diagnoses3, df_diagnoses4], axis=0, join='outer', ignore_index=True)
df_diagnoses.to_csv(f"df_diagnoses_eur.tsv.gz", sep="\t", index=False, compression="gzip")

# merge ICD codes with Phecodes
output_file = "df_diagnoses_phecode_eur.tsv.gz"
chunk_size = 500_000
n = len(df_diagnoses)

if os.path.exists(output_file):
    os.remove(output_file)

for start in range(0, n, chunk_size):
    end = min(start + chunk_size, n)

    print(f"Processing {start:,} - {end:,}")

    chunk = df_diagnoses.iloc[start:end].merge(
        df_phecode_map,
        left_on=["icd_code", "vocabulary_id"],
        right_on=["ICD", "vocabulary_id"],
        how="inner"
    )

    chunk.to_csv(
        output_file,
        sep="\t",
        index=False,
        mode="a",
        header=(start == 0),
        compression="gzip"
    )

    del chunk

df_diagnoses_phecode = pd.read_csv("df_diagnoses_phecode_eur.tsv.gz", sep="\t", usecols=['person_id', 'Phecode'])
df_diagnoses_phecode = df_diagnoses_phecode.drop_duplicates()
df_diagnoses_phecode

df_score = pd.read_csv("pPS_BCX3_Inflammation_scores_eur.txt", sep="\t")
df_score = df_score.rename(columns={"IID": "person_id"})

df_person = pd.read_csv("df_person_eur.tsv.gz", sep="\t")

df_base = (
    df_person[['person_id', 'sex_at_birth_concept_id', 'age']]
    .merge(
        df_score[['person_id', 'SCOREscaled']],
        on='person_id',
        how='inner'
    )
    .dropna(subset=['age', 'sex_at_birth_concept_id', 'SCOREscaled'])
    .copy()
)

print(f"Analysis population: {len(df_base):,}")

# keep 2 most frequent sexes (to avoid "empty" sex column problem)
sex_counts = df_base['sex_at_birth_concept_id'].value_counts()

print(sex_counts)

top2_sex = sex_counts.nlargest(2).index

print("Keeping sex codes:")
print(top2_sex)

df_base = df_base[
    df_base['sex_at_birth_concept_id'].isin(top2_sex)
].copy()

df_base = df_base.reset_index(drop=True)

print(f"Analysis population: {len(df_base):,}")
print(df_base['sex_at_birth_concept_id'].value_counts())

phecode_counts = (
    df_diagnoses_phecode
    .groupby('Phecode')['person_id']
    .nunique()
    .rename('n_cases')
    .reset_index()
)

print(phecode_counts.sort_values('n_cases').head(20))

MIN_CASES = 20

phecode_summary = phecode_counts.copy()

phecode_summary['rare'] = (
    phecode_summary['n_cases'] < MIN_CASES
)
phecode_summary['n_controls'] = (
    len(df_base) - phecode_summary['n_cases']
)
phecode_summary['sufficient_cases'] = (
    phecode_summary['n_cases'] >= MIN_CASES
)

phecode_summary = phecode_summary.sort_values('n_cases')

phecode_summary
print(phecode_summary['rare'].value_counts())
print(phecode_summary['n_cases'].describe())

person_index = pd.Series(
    np.arange(len(df_base), dtype=np.int32),
    index=df_base['person_id']
)

pheno = df_diagnoses_phecode.copy()
pheno['row_idx'] = pheno['person_id'].map(person_index)
pheno = pheno.dropna(subset=['row_idx'])
pheno['row_idx'] = pheno['row_idx'].astype(np.int32)
pheno

X = df_base[
    ['SCOREscaled', 'age', 'sex_at_birth_concept_id']
].copy()

X = pd.get_dummies(
    X,
    columns=['sex_at_birth_concept_id'],
    drop_first=True,
    dtype=float
)

X = sm.add_constant(X).astype(float)

print(X.shape)
X

cases_by_phecode = (
    pheno
    .groupby('Phecode')['row_idx']
    .apply(lambda x: x.to_numpy(dtype=np.int32))
)

print(cases_by_phecode.head())

# run PheWAS
df_results_phecode = run_phewas(
    X=X,
    cases_by_pheno=cases_by_phecode,
    phenotype_counts=phecode_counts,
    min_cases=20
)

df_results_phecode.to_csv(f"df_results_phecode_eur_inflammation.tsv", sep="\t", index=False)

# compute FDR and Bonferroni correction
tested = df_results_phecode[
    df_results_phecode['status'] == 'tested'
].copy()

tested['FDR'] = multipletests(
    tested['p_value'],
    method='fdr_bh'
)[1]

tested['p_bonferroni'] = np.minimum(
    tested['p_value'] * len(tested),
    1.0
)

df_results_phecode = df_results_phecode.merge(
    tested[
        [
            'phenotype',
            'FDR',
            'p_bonferroni'
        ]
    ],
    on='phenotype',
    how='left'
)

df_results_phecode.to_csv(f"df_results_phecode_eur_inflammation_FDR.tsv", sep="\t", index=False)
df_results_phecode
