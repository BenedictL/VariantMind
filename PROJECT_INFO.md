# Project Breakdown & CV Entry

## Project Name Ideas
Here are a few professional names for your project, ranging from descriptive to more abstract:

1.  **VariantScope** (Focuses on visualizing and understanding variants)
2.  **AlphaGenome Explorer** (Directly references the core technology)
3.  **GenomicInsight** (Broad, professional)
4.  **DeepVariant Annotator** (Technical, buzzword-heavy)
5.  **PathoPredict CLI** (Action-oriented)

## CV Project Entry

**Project Title:** genomic-variant-classifier (or one of the names above)
**Role:** Python Developer / Bioinformatics Engineer
**Technologies:** Python, gRPC, REST APIs, Pandas, Jinja2, VCF, Git

**Description:**
Designed and implemented a high-performance command-line tool for variant effect prediction and annotation, integrating deep learning models with public genomic databases.

*   **Core Architecture:** Built a modular Python application to parse VCF files and query the AlphaGenome deep learning API via gRPC for pathogenicity scores.
*   **Multi-Source Annotation:** Integrated the MyVariant.info REST API to enrich variant data with real-time gene symbols, transcription start site (TSS) distances, ClinVar clinical significance, and gnomAD population frequencies.
*   **Advanced Reporting:** Developed a dynamic HTML reporting engine using Jinja2, featuring interactive sorting, color-coded impact classification (High/Medium/Low based on percentile thresholds), and direct links to UCSC Genome Browser and dbSNP.
*   **Optimization:** Implemented batch processing and efficient data structures to handle genomic datasets, ensuring scalability and performance.
*   **DevOps & Testing:** Established a robust testing framework with mock clients for API simulation, unit tests for parsers, and automated CI/CD-ready project structure.

## Key Skills Demonstrated
*   **API Integration:** Handling both gRPC (AlphaGenome) and REST (MyVariant.info) protocols.
*   **Data Processing:** Parsing complex VCF formats and manipulating genomic dataframes.
*   **Software Engineering:** Modular design (`client`, `parser`, `annotator`, `report`), error handling, and CLI argument parsing.
*   **Visualization:** Creating user-friendly, data-rich HTML dashboards.
