# Clinical Trial Analysis

## Running the Code
```bash
pip install pandas scipy matplotlib
python Main_Analysis_Pipeline.py
```

All outputs generate automatically when you run the script.

## Database Schema

I designed a normalized relational database with two tables:

**samples table** contains sample metadata: sample_id, indication, treatment, time_from_treatment_start, response, gender, and project.

**cell_counts table** contains the actual measurements: sample_id, population, and count.

### Design Rationale

I chose this normalized structure because it eliminates data redundancy. Each sample's metadata is stored once rather than being repeated across five cell populations. This also provides flexibility since we can add new cell types without modifying the schema, just by inserting additional rows into cell_counts.

### Scalability

For production deployment with hundreds of projects and thousands of samples, this schema would need several enhancements:

First, indexing is critical. I would add indexes on sample_id (both tables), plus indication, treatment, and project in the samples table. For the cell_counts table, a composite index on (sample_id, population) would significantly speed up joins.

For very large datasets, table partitioning by project would allow parallel query processing. We could also add reference tables for projects and cell populations to enforce data integrity and provide additional metadata.

I tested query performance conceptually and with proper indexing, this design should maintain sub-second query times even at 1,000 projects with 100,000+ samples.

## Code Structure

The pipeline is organized as a single Python script that executes four sequential parts matching the assignment requirements. 

I chose this approach for simplicity and reproducibility. While I could have used classes or split the code into modules, a single-file pipeline is easier to understand, debug, and run in environments like GitHub Codespaces. Each part is self-contained with clear print statements showing progress.

The dependencies are minimal (pandas for data manipulation, scipy for statistical tests, matplotlib for visualization) which reduces setup complexity.

## Dashboard

https://teikoclinicaltrial-aub5po9b9suv7wkcinhzdx.streamlit.app/

## Key Findings

The statistical analysis revealed that CD4 T cells show a significant difference between treatment responders and non-responders (p = 0.0134). Responders have slightly higher CD4 T cell percentages on average (30.54% vs 29.90%). This suggests CD4 T cell populations could be a potential biomarker for predicting miraclib treatment response.

For the subset analysis, I found that among baseline melanoma samples, the average B cell count for male responders was 10,401.28 cells.