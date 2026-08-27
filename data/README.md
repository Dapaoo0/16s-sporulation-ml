# Data

The biological source data are downloaded reproducibly by
`scripts/download_data.py` and retain their upstream licensing terms.

- `raw/`: downloaded archives and mapping files; not tracked by Git.
- `interim/`: extracted or generated matrices; not tracked by Git.
- `processed/`: cleaned modeling data and small committed summaries.

Do not manually edit generated data files. Regenerate them through the
documented scripts instead.

