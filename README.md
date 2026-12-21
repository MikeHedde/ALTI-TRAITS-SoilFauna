# ALTI-TRAITS – Soil Fauna

## Overview

This repository hosts data processing methods, analytical workflows and supporting documentation developed within the soil fauna component of the ALTI-TRAITS project, as part of the French PEPR SolsVivants research programme.

The project investigates the functional diversity of soil fauna in temperate mountain grasslands, with particular emphasis on environmental gradients, ecological interactions and soil functioning.

The repository is intended to support the progressive development, harmonisation and reuse of taxonomic and functional information across soil animal groups.

## Scientific objectives

- Identify and assess existing soil fauna biodiversity datasets.
- Characterise the availability of functional trait information.
- Develop harmonised taxonomic and functional reference datasets.
- Assess the applicability of trait-based approaches across soil animal groups.
- Support future analyses of soil fauna communities, ecological interactions and soil functioning.

## Repository structure

| Directory | Description |
|---|---|
| R/utils | Shared R functions |
| data/raw | Local source datasets, not tracked by Git |
| data/processed | Local intermediate and processed datasets |
| data/metadata | Data sources, versions and provenance |
| L1_FaunalData | Inventory and assessment of existing faunal datasets |
| L2_FunctionalTraits | Harmonised functional trait reference framework |
| [L3_SamplingDesign](L3_SamplingDesign/README.md) | Pilot sampling and measurement effort for community body-dimension distributions |
| docs | Working documents and deliverables, stored locally |

Additional components will be incorporated as the project progresses.

## Main data sources

- GBIF – Global Biodiversity Information Facility
- TAXREF – French national taxonomic reference
- BETSI – Soil animal trait database
- T-SITA – Thesaurus for Soil Invertebrate Trait-based Approaches

## Reproducibility

Analyses are conducted using R. Data sources, extraction dates, processing decisions and software dependencies will be documented.

Source datasets are not necessarily distributed through this repository. Where possible, scripts and associated metadata will enable their retrieval and processing.

Stable releases of the repository will be archived on Zenodo.

## Research programme

PEPR SolsVivants – Understanding interactions in soils to take action.

PC1 – Soil interaction networks.

WP1.3 – Functional traits of soil organisms.

Task 1.3.3 – Functional traits of soil microfauna, mesofauna and macrofauna in temperate mountain grasslands.

## Citation

Citation information and persistent identifiers will be provided with the first archived release.

## Status

Under development – December 2026.
