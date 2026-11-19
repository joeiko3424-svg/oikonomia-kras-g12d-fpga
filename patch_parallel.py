with open("/home/ubuntu/kras_g12d_biorxiv/run_kras_g12d_biorxiv.py", "r") as f:
    src = f.read()

old_block = """    # Step B: Large-Scale Library Ingestion (2,500 ChEMBL 34 + Oral Switch-II + Decoys)
    raw_lib = fetch_chembl_tranches(target_count=2500)
    candidates = []
    for cid, smi, track in raw_lib:
        is_ctrl = (track == "Control")
        pack, props = prepare_3d_ligand(smi, catalog, basic_amine, ref_fp, morgan_gen, enforce_oral=(not is_ctrl), n_confs=8)
        if pack is not None:
            mol_h, pdbqt_str = pack
            v_grid = pack_4096b_voxel_tensor(mol_h, center)
            label = dict((c[0], c[2]) for c in VALIDATION_CONTROLS).get(cid, None)
            candidates.append({
                "Compound_ID": cid,
                "Track": track,
                "SMILES": smi,
                "pdbqt_str": pdbqt_str,
                "voxel_grid": v_grid,
                "Known_Label": label,
                **props,
            })"""

new_block = """    # Step B: Large-Scale Library Ingestion (2,500 ChEMBL 34 + Oral Switch-II + Decoys) on 24 vCPUs
    from concurrent.futures import ProcessPoolExecutor
    raw_lib = fetch_chembl_tranches(target_count=2500)
    label_map = dict((c[0], c[2]) for c in VALIDATION_CONTROLS)

    def _prep_worker(item):
        cid, smi, track = item
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
        cat, b_amine = build_medchem_filters()
        m_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        r_fp = m_gen.GetFingerprint(Chem.MolFromSmiles(mrtx_smi))
        is_ctrl = (track == "Control")
        pack, props = prepare_3d_ligand(smi, cat, b_amine, r_fp, m_gen, enforce_oral=(not is_ctrl), n_confs=4)
        if pack is None:
            return None
        mol_h, pdbqt_str = pack
        v_grid = pack_4096b_voxel_tensor(mol_h, center)
        return {
            "Compound_ID": cid,
            "Track": track,
            "SMILES": smi,
            "pdbqt_str": pdbqt_str,
            "voxel_grid": v_grid,
            "Known_Label": label_map.get(cid, None),
            **props,
        }

    with ProcessPoolExecutor(max_workers=24) as pool:
        candidates = [res for res in pool.map(_prep_worker, raw_lib, chunksize=32) if res is not None]
    print(f"[+] Prepared & voxelized {len(candidates)} drug-like 3D conformers across 24 vCPUs")"""

assert old_block in src, "Target block not found"
src = src.replace(old_block, new_block, 1)
with open("/home/ubuntu/kras_g12d_biorxiv/run_kras_g12d_biorxiv.py", "w") as f:
    f.write(src)
print("[+] Patched successfully for 24-core execution")
