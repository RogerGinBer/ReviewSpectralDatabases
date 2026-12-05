## Beyond database size: chemical coverage and diversity of tandem mass spectrometry databases for metabolomics

This repository contains all scripts needed to reproduce the results presented in the paper.

### Dependencies

This project requires R (>=4.5.0) and Python (3.11) to run. Additionally, an OpenBabel system installation is required to run some of the  `parse_.R` scripts (see below), where missing InChIKey were calculated from SMILES and InChI strings. A conda Python environment with RDKit is required for running the `calculateMurcko.py` script.

For installing all R package dependencies, we provide an `renv.lock` file that can be used with `renv::restore()`.

### Folder structure

- **scripts**: `MainScript.Rmd` serves as a master entrypoint to run all other scripts:
    - *Raw* data parsing scripts, for reading mass  spectrometry data (MGF, MSP), *ad hoc* parsers (XML, custom formats): `parseGNPS.R`, `parseMONA.R`, ... 
    - `prepareStructureDatabases.Rmd` and `prepareSpectralDatabases.Rmd`, that read the data parsed in the previous step, clean columns, remove duplicates, merge tables and add Classyfire ontology metadata and save all identifiers CSV tables in the `results` subfolder.
    - `calculateMurcko.py` that calculates 2D Bemis-Murcko scaffolds and ECPF4 fingerprints from the spectral DB SMILES.
    - `structureOverlap.Rmd`, `spectraStructureOverlap.Rmd`, `spectraMetadataAnalysis.Rmd`, `spectraChemicalDiversity.Rmd`, and `spectraFragmentDiversity.Rmd` are the scripts that generate all figures and supplementary figures/files (except the GMSR coverage section, see below). All except `spectraMetadataAnalysis` and `spectraFragmentDiversity` can be run *as is*, just with the results files deposited in Zenodo as input.
        - `spectraMetadataAnalysis` (Figure 1) uses NIST23 and Agilent-METLIN spectral metadata, which, for licensing restrictions, cannot be shared. However, you can use the file `open_spectral_db_metadata.csv` instead (available in Zenodo), changing the script accordingly.
        - `spectraFragmentDiversity` (Figure 7) requires fragment-level information, which again cannot be shared for commercial databases.

- **results**: where intermediate results (identifier tables, ECPF4 fingerprints, Murcko scaffolds) are stored. For convenience, all files are available at Zenodo (10.5281/zenodo.24780280). We **strongly** recommend you download them and copy/paste them in this folder. If doing so, you can skip to the `Performing analysis and generating plots` section of the `MainScript.Rmd`.
- **panels**: where raw, unedited figure panels are saved.
- **data**, where you would save all the structural and spectral databases raw data. If reproducing the results from scratch (not using the Zenodo files), you must recreate the subfolder path structure in `project_structure.txt`, downloading all databases from their pinned versions, using the appropriate data formats (see Methods section).
- **metabolic_network_analysis**, the GSMR coverage section of the analysis was performed independently from the rest, and so, it has its own folder structure. Download this from the Zenodo in zip format and unpack it here. When running the `structure_network_matching.Rmd` script, it will automatically use the InChIKey identifiers from `data`.
