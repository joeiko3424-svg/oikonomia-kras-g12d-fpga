with open("/home/ubuntu/kras_g12d_biorxiv/run_kras_g12d_biorxiv.py", "r") as f:
    src = f.read()

top_worker = """def _prep_worker(task):
    cid, smi, track, mrtx_smi, center, known_label = task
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
        "Known_Label": known_label,
        **props,
    }

if __name__ == "__main__":"""

old_inner = """    def _prep_worker(item):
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
        candidates = [res for res in pool.map(_prep_worker, raw_lib, chunksize=32) if res is not None]"""

new_call = """    tasks = [(cid, smi, track, mrtx_smi, center, label_map.get(cid, None)) for cid, smi, track in raw_lib]
    with ProcessPoolExecutor(max_workers=24) as pool:
        candidates = [res for res in pool.map(_prep_worker, tasks, chunksize=32) if res is not None]"""

assert 'if __name__ == "__main__":' in src and old_inner in src
src = src.replace('if __name__ == "__main__":', top_worker, 1).replace(old_inner, new_call, 1)

with open("/home/ubuntu/kras_g12d_biorxiv/run_kras_g12d_biorxiv.py", "w") as f:
    f.write(src)
print("[+] Promoted _prep_worker to top-level module scope")
