# ASD Target Genes — Relational Curation Dataset

Relational multi-sheet dataset on Autism Spectrum Disorder (ASD) risk genes (`SHANK3`, `CHD8`, `SYNGAP1`, `PTEN`, `SCN2A`, `GRIN2B`, `ADNP`, `FMR1`), created to showcase relational modeling, biomedical data wrangling, controlled vocabularies, and automated schema validation.

## Relational Schema (`Autism_Spectrum_Disorder.xlsx`)
All three sheets are linked via `HGNC_Symbol`:

- **`ASD_Genes`:** Gene identifiers (`HGNC_Symbol`, `Ensembl_ID`), variant spectrum (`Pathogenic_Variants`), OMIM annotations (`OMIM_Diseases`, `OMIM_Inheritance`), inheritance mode (`Inheritance`), ClinGen/ClinVar status (`ClinGen_Validity`, `ClinVar_Review_Status`, `Disease_Mechanism`, `Evidence_Level`), and gnomAD constraint metrics (`LOEUF_Score`, `LOEUF_Percentile`, `pLI_Score`, `Gene_Length_bp`, `Constraint_Source`).
- **`ASD_Evidence`:** SFARI Gene annotations (`SFARI_Gene_Score`, `SFARI_Category`), ClinGen validity (`ClinGen_Validity`), ASD association and phenotype details (`ASD_Association_Type`, `ASD_Phenotype`, `Inheritance_Evidence`, `Evidence_Description`), and literature reference fields (`Publication_PMID`, `Evidence_Source`, `Evidence_Year`).
- **`Gene_Classification`:** Synthesized classification fields (`ASD_Evidence_Level`, `ASD_Syndromic_Status`, `Genetic_Mechanism`, `Gene_Constraint`, `Pathogenic_Variant_Status`, `Overall_Classification`) and rationale (`Classification_Justification`).

## Sources & Standards
- **Data sources:** `gnomAD v4.1.2`, `ClinGen`, `ClinVar`, `SFARI Gene`, and `OMIM`.
- **Formatting rules:** Dot decimal separator (`.`) for floating-point scores, plain integers without thousands separators for counts/years/percentiles, controlled vocabularies, and clean text without stray control characters or extra spaces.

## Repository Structure
- `Autism_Spectrum_Disorder.xlsx` — Three-sheet relational workbook.
- `src/validate_schema.py` — Automated schema, key-integrity, range, vocabulary, and text-hygiene validator.
- `README.md` — Project overview and usage instructions.

## Run Validation
From the repository root:

```bash
python src/validate_schema.py --file Autism_Spectrum_Disorder.xlsx