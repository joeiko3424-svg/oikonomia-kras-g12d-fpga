# OIK-PAS-V1: Bare-Metal FPGA Spatial Voxel Screening & KRAS G12D Discovery

Open-source pipeline, bare-metal Xilinx UltraScale+ PCIe BAR0 telemetry, crystallographic validation controls, and audited dual-target consensus docking artifacts (`KRAS G12D` PDB `7RPZ` vs. `WT KRAS` PDB `4OBE`).

## Hardware & Validation Summary (`agfi-0b55f06c15a385187`)
- **Silicon Substrate:** Xilinx UltraScale+ (`0000:34:00.0`) on AWS EC2 `f2.6xlarge`
- **Steady-State Core Power ($V_{\text{CCINT}}$):** 6 W | **On-Chip State Footprint:** 0.25 KB ($O(1)$ constant)
- **Latency:** 84.51 ns posted BAR0 write | 880 ns P50 / 1,020 ns P99 read | 87.02 µs P50 C BAR0 stream (536 × 4 KB) | 94.44 µs zero-copy DMA
- **Crystallographic Control (`MRTX1133` / `6IC`):** -14.68 kcal/mol, 0.418 Å heavy-atom RMSD (Protocol A); 2.74 Å Asp12 salt bridge (Protocol B); **1.000 ROC-AUC** active/decoy separation

## Key Artifacts
- `run_kras_g12d_biorxiv.py` & `oikonomia_voxel_dma.c`: End-to-end structural alignment, RDKit/Meeko preparation, bare-metal C BAR0 voxel streamer, and multi-seed AutoDock Vina consensus runner.
- `top_kras_g12d_hits_audited.csv`: Full physicochemical, selectivity ($\Delta\Delta G$), and residue contact table for Track 1 (ChEMBL 34) and Track 2 (Oral-Window Switch-II analogs).
- `biorxiv_kras_g12d_summary.json` & `hardware_telemetry.log`: Raw silicon and validation metrics.
- `complex_G12D_rank1_OIK-G12D-009.pdb` – `rank10.pdb` & `md_500ns_npt.mdp`: PyMOL-ready 3D complexes and GROMACS explicit-solvent NPT parameters.

## Disclaimer
All results are *in silico* computational and hardware benchmarks. No wet-lab synthesis or biochemical assays were performed.
