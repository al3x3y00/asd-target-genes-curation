from __future__ import annotations



import argparse

from pathlib import Path

import pandas as pd



EXPECTED_SHEETS: dict[str, list[str]] = {

    "ASD_Genes": [

        "HGNC_Symbol",

        "Ensembl_ID",

        "Pathogenic_Variants",

        "OMIM_Diseases",

        "Inheritance",

        "LOEUF_Score",

        "Gene_Length_bp",

        "ClinGen_Validity",

        "ClinVar_Review_Status",

        "pLI_Score",

        "LOEUF_Percentile",

        "OMIM_Inheritance",

        "Disease_Mechanism",

        "Constraint_Source",

        "Evidence_Level",

    ],

    "ASD_Evidence": [

        "HGNC_Symbol",

        "SFARI_Gene_Score",

        "SFARI_Category",

        "ClinGen_Validity",

        "ASD_Association_Type",

        "ASD_Phenotype",

        "Inheritance_Evidence",

        "Evidence_Description",

        "Publication_PMID",

        "Evidence_Source",

        "Evidence_Year",

    ],

    "Gene_Classification": [

        "HGNC_Symbol",

        "ASD_Evidence_Level",

        "ASD_Syndromic_Status",

        "Genetic_Mechanism",

        "Gene_Constraint",

        "Pathogenic_Variant_Status",

        "Overall_Classification",

        "Classification_Justification",

    ],

}



ALLOWED_CLINGEN = {"Definitive"}

ALLOWED_CONSTRAINT = {"High constraint", "Moderate-to-high constraint"}

ALLOWED_EVIDENCE_TIER = {"Tier 1 / High"}

ALLOWED_OVERALL = {"High-confidence ASD gene"}

ALLOWED_INHERITANCE = {"Autosomal dominant", "X-linked"}





def check_text_hygiene(df: pd.DataFrame, sheet_name: str, errors: list[str]) -> None:

    for col in df.columns:

        for idx, val in df[col].items():

            if isinstance(val, str):

                row_num = idx + 2

                if any(ch in val for ch in ("\\xa0", "\\t", "\\n", "\\r")):

                    errors.append(f"[{sheet_name}!{col}{row_num}] Special whitespace/control char in {val!r}")

                if val != val.strip():

                    errors.append(f"[{sheet_name}!{col}{row_num}] Leading/trailing whitespace in {val!r}")

                if "  " in val:

                    errors.append(f"[{sheet_name}!{col}{row_num}] Double space in {val!r}")





def validate_workbook(xlsx_path: Path) -> list[str]:

    errors: list[str] = []

    if not xlsx_path.exists():

        return [f"File not found: {xlsx_path}"]



    xl = pd.ExcelFile(xlsx_path)

    missing_sheets = set(EXPECTED_SHEETS) - set(xl.sheet_names)

    if missing_sheets:

        return [f"Missing sheets: {sorted(missing_sheets)}"]



    sheets = {name: pd.read_excel(xlsx_path, sheet_name=name) for name in EXPECTED_SHEETS}



    for name, expected_cols in EXPECTED_SHEETS.items():

        df = sheets[name]

        if list(df.columns) != expected_cols:

            errors.append(f"[{name}] Unexpected columns: {list(df.columns)}")

            return errors

        check_text_hygiene(df, name, errors)



    genes = sheets["ASD_Genes"]

    ev = sheets["ASD_Evidence"]

    cls = sheets["Gene_Classification"]



    if genes["HGNC_Symbol"].isna().any():

        errors.append("[ASD_Genes] Null HGNC_Symbol found.")

    if genes["HGNC_Symbol"].duplicated().any():

        dups = genes.loc[genes["HGNC_Symbol"].duplicated(), "HGNC_Symbol"].tolist()

        errors.append(f"[ASD_Genes] Duplicate HGNC_Symbol keys: {dups}")



    gene_set = set(genes["HGNC_Symbol"].dropna())

    for sub_name, sub_df in [("ASD_Evidence", ev), ("Gene_Classification", cls)]:

        sub_set = set(sub_df["HGNC_Symbol"].dropna())

        if sub_set - gene_set:

            errors.append(f"[{sub_name}] Orphan HGNC_Symbol keys: {sorted(sub_set - gene_set)}")

        if gene_set - sub_set:

            errors.append(f"[{sub_name}] Missing HGNC_Symbol keys: {sorted(gene_set - sub_set)}")



    for idx, row in genes.iterrows():

        r = idx + 2

        sym = row["HGNC_Symbol"]

        ens = str(row["Ensembl_ID"])

        if not ens.startswith("ENSG"):

            errors.append(f"[ASD_Genes!Ensembl_ID{r}] ({sym}) Expected human Ensembl ID starting with 'ENSG', got {ens!r}")

        if row["Inheritance"] not in ALLOWED_INHERITANCE:

            errors.append(f"[ASD_Genes!Inheritance{r}] ({sym}) Unexpected value: {row['Inheritance']!r}")

        if row["OMIM_Inheritance"] not in ALLOWED_INHERITANCE:

            errors.append(f"[ASD_Genes!OMIM_Inheritance{r}] ({sym}) Unexpected value: {row['OMIM_Inheritance']!r}")



        loeuf = row["LOEUF_Score"]

        pli = row["pLI_Score"]

        pct = row["LOEUF_Percentile"]

        bp = row["Gene_Length_bp"]



        if pd.isna(loeuf) or not isinstance(loeuf, (int, float)) or float(loeuf) <= 0:

            errors.append(f"[ASD_Genes!LOEUF_Score{r}] ({sym}) Invalid LOEUF_Score: {loeuf!r}")

        if pd.isna(pli) or not isinstance(pli, (int, float)) or not (0.0 <= float(pli) <= 1.0):

            errors.append(f"[ASD_Genes!pLI_Score{r}] ({sym}) pLI_Score out of [0, 1]: {pli!r}")

        if pd.isna(pct) or int(pct) != pct or not (0 <= int(pct) <= 100):

            errors.append(f"[ASD_Genes!LOEUF_Percentile{r}] ({sym}) Invalid percentile: {pct!r}")

        if pd.isna(bp) or int(bp) != bp or int(bp) <= 0:

            errors.append(f"[ASD_Genes!Gene_Length_bp{r}] ({sym}) Invalid Gene_Length_bp: {bp!r}")

        if row["ClinGen_Validity"] not in ALLOWED_CLINGEN:

            errors.append(f"[ASD_Genes!ClinGen_Validity{r}] ({sym}) Unexpected value: {row['ClinGen_Validity']!r}")



    clingen_map = dict(zip(genes["HGNC_Symbol"], genes["ClinGen_Validity"]))

    for idx, row in ev.iterrows():

        r = idx + 2

        sym = row["HGNC_Symbol"]

        pmid = row["Publication_PMID"]

        yr = row["Evidence_Year"]

        if pd.isna(pmid) or int(pmid) != pmid or int(pmid) <= 0:

            errors.append(f"[ASD_Evidence!Publication_PMID{r}] ({sym}) Invalid PMID: {pmid!r}")

        if pd.isna(yr) or int(yr) != yr or not (1950 <= int(yr) <= 2026):

            errors.append(f"[ASD_Evidence!Evidence_Year{r}] ({sym}) Invalid Evidence_Year: {yr!r}")

        if sym in clingen_map and row["ClinGen_Validity"] != clingen_map[sym]:

            errors.append(f"[ASD_Evidence!ClinGen_Validity{r}] ({sym}) Mismatch with ASD_Genes")



    for idx, row in cls.iterrows():

        r = idx + 2

        sym = row["HGNC_Symbol"]

        if row["ASD_Evidence_Level"] not in ALLOWED_EVIDENCE_TIER:

            errors.append(f"[Gene_Classification!ASD_Evidence_Level{r}] ({sym}) Unexpected value: {row['ASD_Evidence_Level']!r}")

        if row["Gene_Constraint"] not in ALLOWED_CONSTRAINT:

            errors.append(f"[Gene_Classification!Gene_Constraint{r}] ({sym}) Unexpected value: {row['Gene_Constraint']!r}")

        if row["Overall_Classification"] not in ALLOWED_OVERALL:

            errors.append(f"[Gene_Classification!Overall_Classification{r}] ({sym}) Unexpected value: {row['Overall_Classification']!r}")

        just = str(row["Classification_Justification"])

        clauses = [c.strip() for c in just.split(";") if c.strip()]

        if len(clauses) != 3:

            errors.append(f"[Gene_Classification!Classification_Justification{r}] ({sym}) Expected 3 semicolon-separated clauses, got {len(clauses)}")



    return errors





def main() -> int:

    parser = argparse.ArgumentParser(description="Validate ASD relational workbook.")

    parser.add_argument(

        "--file",

        type=Path,

        default=Path("Autism_Spectrum_Disorder.xlsx"),

        help="Path to the Excel workbook",

    )

    args = parser.parse_args()

    errors = validate_workbook(args.file)

    if errors:

        print(f"VALIDATION FAILED ({len(errors)} issue(s)):")

        for err in errors:

            print(f"  - {err}")

        return 1

    print(f"VALIDATION PASSED: {args.file}")

    return 0





if __name__ == "__main__":

    raise SystemExit(main())
