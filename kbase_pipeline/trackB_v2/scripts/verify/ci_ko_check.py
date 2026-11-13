import json, sqlite3, sys
DB = "file:/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/data/derived/fungi_recon.sqlite?mode=ro&immutable=1"
GEN = {"Klactis": "Kluyveromyces_lactis_NRRL_Y_1140_GCF_000002515_2", "Egossypii": "Eremothecium_gossypii_ATCC_10895_GCF_000091025_4",
       "Kphaffii": "Komagataella_phaffii_GS115_GCF_000027005_1", "Ylipolytica": "Yarrowia_lipolytica_CLIB122_GCF_000002525_2",
       "Aoryzae": "Aspergillus_oryzae_RIB40_GCF_000184455_2", "Aterreus": "Aspergillus_terreus_NIH2624_GCF_000149615_1",
       "Chigginsianum": "Colletotrichum_higginsianum_IMI_349063", "Ctropicalis": "Candida_tropicalis_MYA_3404_GCF_000006335_2",
       "Mcircinelloides233": "Mucor_circinelloides_CBS277_49_v2_0", "Mcircinelloides77": "Mucor_circinelloides_CBS277_49_v2_0",
       "Ncrassa": "Neurospora_crassa_OR74A", "Prubens": "Penicillium_rubens_Wisconsin_54_1255_GCF_000226395_1",
       "Rirregularis": "Rhizophagus_irregularis_iRi1574_GLOIN", "Rtoruloides": "Rhodotorula_toruloides_NP11_GCF_000320785_1",
       "Sstipitis": "Scheffersomyces_stipitis_CBS_6054_GCF_000209165_1", "Umaydis": "Ustilago_maydis_521_GCF_000328475_2"}
ci = json.load(open(sys.argv[1]))
pur = json.load(open("/scratch/afreiburger/biot_poplar/vendor_janaka/ci_family_purge_v3.json"))
CIKO = set(pur["canonical_ci_ko"])
c = sqlite3.connect(DB, uri=True)
out = {}
for org, genes in sorted(ci.items()):
    g_id = GEN.get(org)
    rows = {}
    for g in genes:
        cand = [g]
        if org == "Mcircinelloides77": cand += ["MUCCIDRAFT_" + g]
        anns = []
        for gg in cand:
            anns = c.execute("select source,ko,description from independent_annotations where genome_id=? and gene_id=?", (g_id, gg)).fetchall()
            if anns: break
        kos = set()
        for s, ko, d in anns:
            kos |= {k for k in (ko or "").replace(",", ";").split(";") if k}
        desc = "; ".join(sorted({(d or "")[:60] for s, ko, d in anns if d}))
        rows[g] = {"kos": sorted(kos), "ci_ko": bool(kos & CIKO), "annotated": bool(anns), "desc": desc}
    out[org] = rows
    n = len(genes); nci = sum(r["ci_ko"] for r in rows.values()); nann = sum(r["annotated"] for r in rows.values())
    print(f"{org:20} nCI={n:3} annotated={nann:3} canonicalCI_KO={nci:3}")
    for g, r in rows.items():
        if not r["ci_ko"]:
            print(f"     non-CI-KO: {g} {r['kos']} {r['desc'][:120]}")
json.dump(out, open(sys.argv[2], "w"), indent=1)
