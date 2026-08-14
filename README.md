# Integrated Transcriptomic, Molecular Docking, and Molecular Dynamics Analysis Pipeline for Osteoarthritis

## Overview
This repository contains the complete analysis pipeline, scripts, and simulation datasets used in our study investigating the molecular pathogenesis and therapeutic targets of Osteoarthritis (OA) under environmental toxicant exposure (Microcystin-LR, MC-LR). The workflow integrates bulk RNA-seq transcriptomics, machine learning feature selection, molecular docking, and all-atom molecular dynamics (MD) simulations.

---

## 🧬 Study Background
Osteoarthritis (OA) is a prevalent degenerative joint disease characterized by cartilage degradation, subchondral bone remodeling, and chronic synovial inflammation. Environmental toxins such as MC-LR have emerged as potential exacerbating risk factors for chondrocyte dysfunction and cartilage matrix catabolism. This project provides a multi-omics computational framework to identify diagnostic biomarkers and elucidate dynamic binding mechanisms of candidate therapeutic targets.

---

## 🔬 Study Design and Computational Workflow

```text
               [ Bulk RNA-seq Datasets (GEO) ]
                              │
                              ▼
        [ Batch Correction & Differential Expression (DEG) ]
                              │
                              ▼
    [ WGCNA / PPI Network Hub Genes / Immune Infiltration ]
                              │
                              ▼
   [ Machine Learning (LASSO, SVM-RFE, RF) & SHAP Explanations ]
                              │
                              ▼
         [ Core Target Genes & Clinical Nomogram/DCA ]
                              │
               ┌──────────────┴──────────────┐
               ▼                             ▼
    [ Molecular Docking ]       [ All-Atom MD Simulation (100 ns) ]
  (Binding Affinity & Poses)    (RMSD, RMSF, Rg, H-Bonds & 2D-FEL)
