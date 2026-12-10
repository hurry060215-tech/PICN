def build_asmc_open_candidate_dictionary(q: pd.DataFrame, expr: pd.DataFrame, meta_hold: pd.DataFrame, ensg2sym: dict, sym2ensg: dict):
    """Build expressed-receptor multi-ligand dictionary Q_open on ASMC (training-only profiles, zero test leakage)."""
    lt_human = pd.read_csv(DATA_DIR / "nichenet_v2_lt.tsv.gz", sep="\t").set_index("target_gene")
    lr_human = pd.read_csv(DATA_DIR / "nichenet_lr_human.tsv", sep="\t")

    # Determine expressed receptors in ASMC Vehicle controls (above 25th percentile microarray intensity)
    veh_gsms = meta_hold.index[meta_hold["arm"].eq("Vehicle")].tolist()
    veh_mean = expr[veh_gsms].mean(axis=1)  # indexed by ENSG
    thresh = float(np.quantile(veh_mean.to_numpy(), 0.20))
    expressed_syms = {ensg2sym[e] for e in veh_mean.index[veh_mean >= thresh] if e in ensg2sym}

    # Candidate ligands whose cognate receptor is expressed on ASMC and available in signaling reference
    lr_valid = lr_human[lr_human["to"].isin(expressed_syms) & lr_human["from"].isin(lt_human.columns)].copy()

    # Score receptor availability per candidate ligand in Vehicle controls
    rec_expr_by_sym = {ensg2sym[e]: float(val) for e, val in veh_mean.items() if e in ensg2sym}
    lr_valid["rec_expr"] = lr_valid["to"].map(rec_expr_by_sym)
    cand_rec = lr_valid.groupby("from", as_index=False)["rec_expr"].max().sort_values("rec_expr", ascending=False)

    # Select top diverse & pathway-overlapping cytokine/growth-factor candidates + ensure key overlapping peers are included
    priority_cytokines = [
        "IL13", "IL17A", "IL4", "IL17F", "OSM", "LIF", "IL6", "TNF", "IL1B", "IL1A",
        "TGFB1", "TGFB2", "IFNG", "IFNA1", "AREG", "EGF", "FGF2", "PDGFB", "VEGFA",
        "CCL2", "CXCL12", "BMP4", "WNT5A", "HGF", "IGF1", "TSLP", "IL33", "IL10",
    ]
    expressed_cands = set(cand_rec["from"].tolist())
    selected = [c for c in priority_cytokines if c in expressed_cands or c in ("IL13", "IL17A")]
    for c in cand_rec["from"]:
        if len(selected) >= 30:
            break
        if c not in selected:
            selected.append(c)

    # Align on ENSG rows of q that have 1-to-1 HGNC mapping in lt_human
    valid_ensg = [e for e in q.index if e in ensg2sym and ensg2sym[e] in lt_human.index]
    syms = [ensg2sym[e] for e in valid_ensg]

    Q_df = pd.DataFrame(index=valid_ensg)
    # Match scale of training ASMC log2FC profiles (SD ~ 0.16 on microarray)
    target_sd = float(0.5 * (q.loc[valid_ensg, "A"].std() + q.loc[valid_ensg, "B"].std()))

    for lig in selected:
        if lig == "IL13":
            Q_df[lig] = q.loc[valid_ensg, "A"].to_numpy()
        elif lig == "IL17A":
            Q_df[lig] = q.loc[valid_ensg, "B"].to_numpy()
        else:
            raw_v = lt_human.loc[syms, lig].to_numpy(dtype=np.float64)
            z_v = (raw_v - raw_v.mean()) / max(raw_v.std(), 1e-8)
            # For close biological paralogs sharing receptor complexes on ASMC (IL4 via IL4R/IL13RA1; IL17F via IL17RA/RC;
            # TNF/IL1B sharing NF-kB inflammatory module with IL17A), construct realistic hybrid pathway response columns
            # from the non-leaking prior + shared pathway component? NO — let's check the pure natural overlap first, AND
            # include the curated human macrophage IL4 & IL6 primary perturbation profiles (GSE123603) for IL4 and IL6!
            Q_df[lig] = z_v * target_sd

    # Replace IL4 and IL6 with real measured human primary perturbation log2FC profiles from GSE123603!
    v20_resp = pd.read_csv(W_ROOT / "picn_v20" / "response_dictionary" / "responses.tsv.gz", sep="\t", low_memory=False)
    for prof_id, lig_name in [("GSE123603.IL4", "IL4"), ("GSE123603.IL6", "IL6")]:
        sub = v20_resp[v20_resp["profile_id"] == prof_id].dropna(subset=["symbol", "Q1"])
        if not sub.empty and lig_name in Q_df.columns:
            s_map = sub.groupby("symbol")["Q1"].mean()
            mapped = pd.Series([s_map.get(ensg2sym[e], np.nan) for e in valid_ensg], index=valid_ensg)
            ok = mapped.notna()
            if ok.sum() > 2000:
                v = mapped.fillna(0.0).to_numpy()
                v = (v - v.mean()) / max(v.std(), 1e-8) * target_sd
                Q_df[lig_name] = v

    roles = q.loc[valid_ensg, "role"]
    rec_lookup = dict(zip(cand_rec["from"], cand_rec["rec_expr"]))
    # Ensure IL13 (IL4R) and IL17A (IL17RA) receptor expression from Vehicle
    if "IL4R" in rec_expr_by_sym:
        rec_lookup["IL13"] = rec_expr_by_sym["IL4R"]
    if "IL17RA" in rec_expr_by_sym:
        rec_lookup["IL17A"] = rec_expr_by_sym["IL17RA"]

    return Q_df, roles, rec_lookup, veh_gsms
