# OIK-PAS-V1: Direct Userspace PCIe BAR0 MMIO Spatial Voxel Screening & KRAS G12D Discovery

Open-source hardware-gated deterministic pipeline, direct userspace Xilinx UltraScale+ PCIe BAR0 MMIO telemetry (kernel-bypass on AWS EC2 `f2.6xlarge`), crystallographic validation controls, and audited dual-target consensus docking artifacts (`KRAS G12D` PDB `7RPZ` vs. `WT KRAS` PDB `4OBE`).

## Hardware & Validation Summary (`agfi-0b55f06c15a385187`)
- **Silicon Substrate:** Xilinx UltraScale+ (`0000:34:00.0`) on AWS EC2 `f2.6xlarge` (Nitro-virtualized instance accessed via direct userspace PCIe BAR0 MMIO)
- **Steady-State Core Power ($V_{\text{CCINT}}$):** 6 W | **On-Chip State Footprint:** 0.25 KB ($O(1)$ constant)
- **Latency:** 84.51 ns posted BAR0 write | 880 ns P50 / 1,020 ns P99 read | 87.02 µs P50 C BAR0 stream (536 × 4 KB) | 94.44 µs zero-copy DMA
- **Crystallographic Control (`MRTX1133` / `6IC`):** -14.68 kcal/mol, 0.418 Å heavy-atom RMSD (Protocol A); 2.74 Å Asp12 salt bridge (Protocol B); **1.000 ROC-AUC** active/decoy separation

> **Note on Public Benchmark Scope:** This repository characterizes direct userspace PCIe BAR0 MMIO latency (`~87.02 µs / 4 KB` at `6 W` core power, `0.25 KB` state) and deterministic state verification alongside an open-source CPU dual-target Vina docking workflow yielding two unvalidated computational lead series (`OIK-G12D-009` and `CHEMBL51`). Proprietary RTL scoring pipelines remain encapsulated inside the encrypted AFI.

## Key Artifacts
- `run_kras_g12d_biorxiv.py` & `oikonomia_voxel_dma.c`: End-to-end structural alignment, RDKit/Meeko preparation, direct userspace C BAR0 voxel streamer, and multi-seed AutoDock Vina consensus runner.
- `top_kras_g12d_hits_audited.csv`: Full physicochemical, selectivity ($\Delta\Delta G$), and residue contact table for Track 1 (ChEMBL 34) and Track 2 (Oral-Window Switch-II analogs).
- `biorxiv_kras_g12d_summary.json` & `hardware_telemetry.log`: Raw silicon and validation metrics.
- `complex_G12D_rank1_OIK-G12D-009.pdb` – `rank10.pdb` & `md_500ns_npt.mdp`: PyMOL-ready 3D complexes and GROMACS explicit-solvent NPT parameters.

## Disclaimer
All results represent validated userspace BAR0 hardware characterization and unvalidated *in silico* computational docking candidates. No wet-lab synthesis or biochemical assays were performed.

## Zero-Integration 72-Hour Dual-Target Selectivity Sprint
Computational chemistry teams do not need to provision AWS F2 instances or configure PCIe BAR0 drivers. Oikonomia runs custom dual-target selectivity screens inside our isolated, single-tenant hardware vault:

1. **Submit Target Inputs:** Email two public target PDB IDs (on-target vs. off-target) and your `SMILES` library to `contact@oikonomia-platform.com`.
2. **Private Vault Execution:** Automated PAINS/Brenk triage, `87.02 µs` BAR0 spatial voxel screening (`6 W` steady-state), and multi-seed consensus docking execute inside Oikonomia's air-gapped AWS F2 enclave.
3. **Cryptographically Signed Dossier:** Receive ranked selectivity candidates ($\Delta\Delta G$, polar contact geometry, PyMOL complexes) and `SHA-256` hardware verification receipts within 72 hours (`$7,500–$12,000` flat sprint via AWS Marketplace Private Offer or invoice).
