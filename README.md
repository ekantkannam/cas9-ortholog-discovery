# Cas9 Ortholog Discovery Pipeline

## Overview
This repository contains an automated computational pipeline for mining and analyzing compact Cas9 orthologs. The objective is to identify smaller Cas9 variants suitable for AAV (Adeno-Associated Virus) delivery vectors in gene-editing therapies, overcoming the packaging size constraints of standard *SpCas9*.

## Project Structure
- `scripts/cas9_pipeline.py`: The core production script for fetching, filtering, and aligning sequences via the NCBI Entrez API.
- `results/`: Contains the generated sequence identity heatmap (`.png`) and raw ortholog dataset (`.csv`).
- `notebooks/`: Contains the exploratory Jupyter Notebook (`cas9_analysis.ipynb`) detailing the methodology.

## Installation & Usage
**1. Install Dependencies:**
Ensure you have the required bioinformatics and data science libraries installed:
```bash
pip install -r requirements.txt