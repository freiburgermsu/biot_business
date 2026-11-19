"""biot_model_tools: KBase model loading, ATP-yield test harness, reaction-direction
restoration, energy-cycle audit and CFCMM mitochondrial ETC graft.

All KBase access is READ-ONLY (Workspace get_objects2 through cobrakbase). Nothing is
written to KBase and no job is submitted. The token is read from ~/.kbase/token by
_kbase_api() and never printed, logged or returned.

Main entry points
-----------------
fetch_kbase_object(ref)                 raw KBase object JSON (cached under ./cache)
load_kbase_model(name_or_id, ws)        cobra.Model via cobrakbase FBAModelBuilder
apply_media(model, media)               close every boundary, open the listed exchanges
atp_test_media(carbon, aerobic)         CFCMM-convention ATP-test medium
atp_yield(model, carbon_cpd, aerobic)   max ATP hydrolysis per unit carbon uptake
run_atp_matrix(model)                   the 5-condition matrix (+ optional KO variants)
restore_directions(model, ...)          layered direction restoration (DB / template / rules)
audit_energy_cycles(model, ...)         iterative ATP-from-nothing cycle breaking (logged)
respiration_inventory(model)            every ETC / H+-ATPase / NADH:Q reaction, tagged
graft_cfcmm_etc(model, cfcmm_model)     replace native ETC with the CFCMM chain
"""
import os
import re
import csv
import glob
import json
import copy
import hashlib
import logging

import cobra
from cobra import Reaction, Metabolite

logger = logging.getLogger("biot_model_tools")

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE_DIR = os.path.join(HERE, "cache")
# BIOT_MSDB_DIR (set by ../run_all.sh) points at a pinned snapshot of the ModelSEED DB TSVs; the live checkout below
# is shared with other projects and its branch can change during a run
# Integration round: when BIOT_MSDB_DIR is unset the pinned snapshot in cache/ is the default (if present), never the
# live checkout, because restore_directions' hydrolysis guard now reads the DB on every call.
_MSDB_SNAPSHOT = os.path.join(HERE, "cache", "ModelSEEDDatabase_5389554a", "Biochemistry")
MSDB_DIR = os.environ.get("BIOT_MSDB_DIR") or (_MSDB_SNAPSHOT if os.path.isdir(_MSDB_SNAPSHOT)
                                               else os.path.expanduser("~/Documents/ModelSEEDDatabase/Biochemistry"))

# --------------------------------------------------------------------------------------
# constants
# --------------------------------------------------------------------------------------
# CFCMM ATP-test convention (synthesis.md step 4): H2O, Pi, CO2, H+, NH3, sulfate, Fe2+, Na+, K+
ATP_TEST_BASE = {
    "cpd00001": "H2O", "cpd00009": "Phosphate", "cpd00011": "CO2", "cpd00067": "H+",
    "cpd00013": "NH3", "cpd00048": "Sulfate", "cpd10515": "Fe2+", "cpd00971": "Na+",
    "cpd00205": "K+",
}
O2 = "cpd00007"
GLUCOSE = "cpd00027"
ACETATE = "cpd00029"

DEFAULT_CONDITIONS = [
    # label, carbon cpd, aerobic
    ("glucose_aerobic", GLUCOSE, True),
    ("glucose_anaerobic", GLUCOSE, False),
    ("no_carbon_aerobic", None, True),
    ("acetate_aerobic", ACETATE, True),
    ("acetate_anaerobic", ACETATE, False),
]

# expected CFCMM values (paper / KBase FBA objects 251530/95,97,99,101,105,108)
CFCMM_TARGETS = {
    "glucose_aerobic": 30.0, "glucose_aerobic_noCI": 22.0, "glucose_aerobic_AOX_CIIIko": 12.0,
    "glucose_aerobic_noCI_AOX_CIIIko": 4.0, "glucose_anaerobic": 2.0,
    "no_carbon_aerobic": 0.0, "acetate_aerobic": 8.25, "acetate_anaerobic": 0.0,
}

# nucleotide classes (ModelSEED ids)
NTP = {"cpd00002", "cpd00038", "cpd00062", "cpd00052", "cpd00068", "cpd00115", "cpd00241",
       "cpd00356", "cpd00357", "cpd00358"}
NDP = {"cpd00008", "cpd00031", "cpd00014", "cpd00096", "cpd00090", "cpd00177", "cpd00295",
       "cpd00533", "cpd00297", "cpd00978"}
NMP = {"cpd00018", "cpd00126", "cpd00091", "cpd00046", "cpd00114"}
PI, PPI, H2O, HPLUS = "cpd00009", "cpd00012", "cpd00001", "cpd00067"
ATP, ADP = "cpd00002", "cpd00008"
NADH, NAD, NADPH, NADP = "cpd00004", "cpd00003", "cpd00005", "cpd00006"
CYT_C = {"cpd00109", "cpd00110"}           # ferri-/ferro-cytochrome c
# respiratory (membrane-pool) quinones / quinols; biosynthetic UQ intermediates are excluded
ETC_QUINONES = {"cpd15290", "cpd15291", "cpd11665", "cpd11669", "cpd15560", "cpd15561",
                "cpd01351", "cpd25914", "cpd15500", "cpd15499", "cpd11451", "cpd15352", "cpd15353"}

# legitimate ATP/NTP-forming reactions (substrate-level phosphorylation, NDK/AK interconversion)
# that the cycle audit must never re-orient.
NTP_FORMING_WHITELIST = {
    "rxn01100",  # phosphoglycerate kinase
    "rxn00148", "rxn35242",  # pyruvate kinase (35242 = CFCMM variant)
    "rxn00285",  # succinyl-CoA synthetase (ADP)
    "rxn00225",  # acetate kinase
    "rxn00097", "rxn00237", "rxn00839", "rxn01353", "rxn00119", "rxn00710", "rxn00708",
    "rxn01673", "rxn00239", "rxn00409", "rxn00117", "rxn01145", "rxn01219", "rxn00365",
    "rxn01509", "rxn01512", "rxn00104", "rxn03011",  # adenylate / nucleoside-(di)phosphate kinases
    "rxn08173",  # mitochondrial F1Fo ATP synthase (CFCMM)
    "rxn00062",  # ATP hydrolysis (objective)
}

# CFCMM mitochondrial ETC (synthesis.md step 3) and supporting c0<->m0 transport
CFCMM_ETC_GRAFT = {
    "frxn13726_m0": "Complex I, NADH:ubiquinone-6 oxidoreductase (4 H+ m0->c0)",
    "frxn35348_m0": "Complex III, ubiquinol-6:cytochrome c reductase (4 H+ to c0)",
    "rxn35347_m0": "Complex IV, cytochrome c oxidase (4 H+ m0->c0 per O2)",
    "rxn08173_m0": "F1Fo ATP synthase (4 H+ c0->m0 per ATP)",
    "rxn09780_c0": "ADP/ATP carrier, H+-coupled (1 H+ c0->m0)",
    "rxn09523_m0": "internal NADH dehydrogenase NDI1 (non-pumping)",
    "rxn09524_m0": "external NADH dehydrogenase NDE1/2 (non-pumping, cytosolic NADH)",
    "rxn09417_m0": "succinate dehydrogenase (Complex II)",
}
CFCMM_SUPPORT_TRANSPORT = {
    "O2tm_m0": "O2 c0<->m0", "CO2tm_m0": "CO2 c0<->m0", "H2Otm_c0": "H2O c0<->m0",
    "rxn09121_c0": "Pi c0<->m0 (uncoupled; CFCMM charges the Pi/H+ cost in rxn09780_c0)",
}
AOX_ID = "frxn16346_m0"
BACTERIAL_ETC_BASE = ["rxn10122", "rxn10806", "rxn10042", "rxn10113", "rxn13726", "rxn06108"]


# --------------------------------------------------------------------------------------
# KBase access (read only)
# --------------------------------------------------------------------------------------
def _kbase_api():
    import cobrakbase
    with open(os.path.expanduser("~/.kbase/token")) as fh:
        token = fh.read().strip()
    api = cobrakbase.KBaseAPI(token)
    del token
    return api


def _ref_key(name_or_id, ws):
    if ws is None:
        return str(name_or_id).replace("/", "_")
    return f"{ws}_{name_or_id}".replace("/", "_")


def fetch_kbase_object(name_or_id, ws=None, force=False, cache_dir=CACHE_DIR):
    """READ a KBase workspace object (never writes). Returns {'info','data'}; caches JSON.

    name_or_id: 'ws/obj/ver' ref string, or an object name / numeric id together with ws.
    """
    os.makedirs(cache_dir, exist_ok=True)
    path = os.path.join(cache_dir, _ref_key(name_or_id, ws) + ".json")
    if os.path.exists(path) and not force:
        with open(path) as fh:
            return json.load(fh)
    api = _kbase_api()
    spec = api.process_workspace_identifiers(name_or_id if ws is not None else str(name_or_id), ws)
    res = api.get_objects2({"objects": [spec]})
    if res is None:
        raise RuntimeError(f"KBase object {ws}/{name_or_id} could not be read")
    obj = res["data"][0]
    out = {"info": obj["info"], "data": obj["data"]}
    with open(path, "w") as fh:
        json.dump(out, fh)
    info = obj["info"]
    abs_path = os.path.join(cache_dir, f"{info[6]}_{info[0]}_{info[4]}.json")
    if abs_path != path and not os.path.exists(abs_path):
        with open(abs_path, "w") as fh:
            json.dump(out, fh)
    return out


def _shorten_reaction_ids(data, max_len=120):
    """cobrakbase turns '-' into '__DASH__'; some MetaCyc-derived ids then exceed the
    255-char variable-name limit of GLPK/Gurobi. Shorten those ids deterministically and
    keep the original in a map (stored later in reaction.notes['kbase_id'])."""
    id_map = {}
    for r in data["modelreactions"]:
        rid = r["id"]
        if len(rid.replace("-", "__DASH__")) > max_len:
            h = hashlib.md5(rid.encode()).hexdigest()[:8]
            cmp_sfx = rid.rsplit("_", 1)[-1]
            new = re.sub(r"[^A-Za-z0-9]", "", rid[:40]) + "_h" + h + "_" + cmp_sfx
            id_map[new] = rid
            r["id"] = new
    return id_map


def make_deterministic(model):
    """Round 2: pin solver settings that make LP vertices (and hence the audit picks, which depend on
    pFBA ties) reproducible: Gurobi single thread + dual simplex (the default 'automatic' LP method
    may run the non-deterministic concurrent optimizer). No-op for other solvers. Must be re-applied
    after model.copy() (a copy gets a new solver object). Returns the model."""
    try:
        if "gurobi" in type(model.solver).__module__:
            p = model.solver.problem.Params
            p.Threads = 1
            p.Method = 1
            p.Seed = 0
            p.OutputFlag = 0
    except Exception as e:  # pragma: no cover
        logger.warning("make_deterministic: %s", e)
    return model


def sort_model(model):
    """Round 2: canonical reaction/metabolite/gene order (model_from_dict(model_to_dict(m, sort=True)))
    so that solver ties are broken identically in every run. Keeps model.notes."""
    from cobra.io import model_to_dict, model_from_dict
    notes = dict(model.notes)
    m2 = model_from_dict(model_to_dict(model, sort=True))
    m2.notes.update(notes)
    return make_deterministic(m2)


def load_kbase_model(name_or_id, ws=None, use_cache=True, solver=None, sort=False):
    """Load a KBaseFBA.FBAModel as a cobra.Model through cobrakbase.

    Keeps: original KBase ids in reaction.notes['kbase_id'] (all reactions),
    model.notes['kbase_ref'] / ['kbase_name'] / ['template_ref'].
    sort=True (round 2; default False keeps round-1 behaviour for existing callers): return
    sort_model(model), i.e. sorted ids and deterministic solver settings.
    """
    if solver:
        cobra.Configuration().solver = solver
    d = fetch_kbase_object(name_or_id, ws, force=not use_cache)
    return _model_from_kbase_obj(d, sort=sort)


def load_fbamodel_file(path, ref, name=None, sort=False, solver=None):
    """Integration round (2026-11-13): load a KBaseFBA.FBAModel *data* dict saved as local JSON (e.g. the
    Track A v2 emulated drafts trackA_v2/results/full/<org>_full.fbamodel.json, which are not workspace
    objects) with exactly the same cobrakbase build, id shortening and notes as load_kbase_model.
    ref = 'ws/obj/ver'-like label written into model.notes['kbase_ref'] (info[6]/info[0]/info[4])."""
    if solver:
        cobra.Configuration().solver = solver
    with open(path) as fh:
        data = json.load(fh)
    data = data.get("data", data) if isinstance(data, dict) and "modelreactions" not in data else data
    ws, obj, ver = (str(ref).split("/") + ["0", "0", "0"])[:3]
    info = [int(obj) if obj.isdigit() else 0, name or data.get("id", os.path.basename(path)),
            "KBaseFBA.FBAModel-15.0", "", int(ver) if ver.isdigit() else 0, "", int(ws) if ws.isdigit() else 0,
            "", "", 0, {}]
    m = _model_from_kbase_obj({"info": info, "data": data}, sort=sort)
    m.notes["kbase_ref"] = str(ref)
    m.notes["source_file"] = os.path.abspath(path)
    return m


def _model_from_kbase_obj(d, sort=False):
    """Shared body of load_kbase_model / load_fbamodel_file (unchanged round-2 logic)."""
    from cobrakbase.core.kbasefba.fbamodel_builder import FBAModelBuilder
    from cobrakbase.kbase_object_info import KBaseObjectInfo
    data = copy.deepcopy(d["data"])
    orig_ids = [r["id"] for r in data["modelreactions"]]
    id_map = _shorten_reaction_ids(data)
    builder = FBAModelBuilder.from_kbase_json(data, KBaseObjectInfo(d["info"]))
    model = builder.build()
    info = d["info"]
    model.notes["kbase_ref"] = f"{info[6]}/{info[0]}/{info[4]}"
    model.notes["kbase_name"] = info[1]
    model.notes["template_ref"] = d["data"].get("template_ref", "")
    # original id for every reaction (cobrakbase strips 'R-' and maps '-' -> '__DASH__')
    from cobrakbase.core.kbasefba.fbamodel_reaction import _build_rxn_id
    back = {}
    for oid in orig_ids:
        back[_build_rxn_id(oid)] = oid
    for new, oid in id_map.items():
        back[_build_rxn_id(new)] = oid
    for r in model.reactions:
        if r.id in back:
            r.notes["kbase_id"] = back[r.id]
    # direction field as stored in KBase (for audit)
    dirs = {_build_rxn_id(x["id"]): x["direction"] for x in data["modelreactions"]}
    for r in model.reactions:
        if r.id in dirs:
            r.notes["kbase_direction"] = dirs[r.id]
    # solver-safe ids (':' etc. break LP-format round trips, e.g. 'tr-mlt:h_e0')
    bad = re.compile(r"[^A-Za-z0-9_.\-]")
    for r in list(model.reactions):
        if bad.search(r.id):
            r.notes.setdefault("kbase_id", r.id)
            r.id = bad.sub("_", r.id)
    for m in list(model.metabolites):
        if bad.search(m.id):
            m.notes["kbase_id"] = m.id
            m.id = bad.sub("_", m.id)
    model.repair()
    if sort:
        return sort_model(model)
    return model


def load_kbase_media(name_or_id, ws=None):
    """KBaseBiochem.Media -> {cpd_id: (lb, ub)} (minFlux/maxFlux as uptake-negative bounds)."""
    d = fetch_kbase_object(name_or_id, ws)
    out = {}
    for mc in d["data"]["mediacompounds"]:
        cid = mc["compound_ref"].split("/")[-1]
        out[cid] = (mc.get("minFlux", -100), mc.get("maxFlux", 100))
    return out


# --------------------------------------------------------------------------------------
# metabolite / reaction helpers
# --------------------------------------------------------------------------------------
def base_id(met):
    mid = met.id if hasattr(met, "id") else str(met)
    return mid.rsplit("_", 1)[0] if re.search(r"_[a-z]\d+$", mid) else mid


def met_class(met):
    """Return a currency class for a metabolite, resolving custom-namespace duplicates by name."""
    b = base_id(met)
    name = (getattr(met, "name", "") or "").strip()
    nl = name.lower()
    if b == HPLUS or nl in ("h+", "h(+)", "proton", "hydron") or nl.startswith(("h(+) ", "h+ ")):
        return "H"
    if b == H2O or nl in ("h2o", "water"):
        return "H2O"
    if b == PI or nl in ("phosphate", "orthophosphate", "hydrogenphosphate"):
        return "Pi"
    if b == PPI or nl in ("ppi", "diphosphate", "pyrophosphate"):
        return "PPi"
    if b == O2 or nl in ("o2", "oxygen", "dioxygen"):
        return "O2"
    if b in NTP or name in ("ATP", "GTP", "UTP", "CTP", "ITP", "dATP", "dGTP", "dCTP", "TTP", "dTTP", "dUTP"):
        return "NTP"
    if b in NDP or name in ("ADP", "GDP", "UDP", "CDP", "IDP", "dADP", "dGDP", "dCDP", "dTDP", "dUDP"):
        return "NDP"
    if b in NMP or name in ("AMP", "GMP", "UMP", "CMP", "IMP"):
        return "NMP"
    if b in (NADH, NADPH) or name in ("NADH", "NADPH"):
        return "NAD(P)H"
    if b in (NAD, NADP) or name in ("NAD", "NADP", "NAD+", "NADP+"):
        return "NAD(P)"
    if b in CYT_C or ("cytochrome c" in nl and "oxidase" not in nl):
        return "cytc"
    if b in ETC_QUINONES or nl in ("ubiquinone", "ubiquinol", "qh2", "q", "menaquinone",
                                   "menaquinol") or re.match(r"^(ubiquinon|ubiquinol|menaquinon|menaquinol)", nl):
        return "Q"
    return None


def reaction_compartments(rxn):
    return {m.compartment for m in rxn.metabolites}


def _coef_by_class(rxn, cls, compartment=None):
    tot = 0.0
    for m, c in rxn.metabolites.items():
        if met_class(m) == cls and (compartment is None or m.compartment == compartment):
            tot += c
    return tot


def proton_translocation(rxn):
    """Net H+ coefficient per compartment (only if H+ appears in >=2 compartments)."""
    per = {}
    for m, c in rxn.metabolites.items():
        if met_class(m) == "H":
            per[m.compartment] = per.get(m.compartment, 0.0) + c
    return per if len(per) >= 2 else {}


def _is_nucleotide_carrier(rxn):
    """Same nucleotide class (NTP/NDP) present in two compartments with opposite signs
    (e.g. ADP/ATP carrier ATP_m + ADP_c <=> ATP_c + ADP_m)."""
    by = {}
    for m, c in rxn.metabolites.items():
        k = met_class(m)
        if k in ("NTP", "NDP"):
            by.setdefault((k, base_id(m)), {})[m.compartment] = c
    for (k, b), d in by.items():
        if len(d) >= 2 and min(d.values()) < 0 < max(d.values()):
            return True
    return False


def classify_energy_reaction(rxn):
    """Tag a reaction with energy-metabolism roles. Returns a sorted list of tags."""
    if rxn.boundary:
        return []
    tags = set()
    cls = {}
    for m, c in rxn.metabolites.items():
        k = met_class(m)
        if k:
            cls.setdefault(k, []).append((m, c))
    cmps = reaction_compartments(rxn)
    htrans = proton_translocation(rxn)
    has = lambda k: k in cls
    if htrans:
        tags.add("H+_translocating")
    if has("NTP") and has("NDP") and has("Pi") and len(cmps) > 1:
        # ATP-coupled transport or H+-ATPase / ATP synthase
        if htrans:
            tags.add("H+-ATPase/ATP_synthase")
        else:
            tags.add("ATPase-coupled_transport")
    if has("O2") and (has("cytc") or has("Q")):
        q_or_c = [m for m, _ in cls.get("Q", []) + cls.get("cytc", [])]
        tags.add("terminal_oxidase" if any(
            base_id(m) in ETC_QUINONES or met_class(m) == "cytc" for m in q_or_c) else "O2+quinone(other)")
    if has("Q") and has("cytc"):
        tags.add("Q:cytc_reductase(CIII-like)")
    if has("NAD(P)H") and has("Q") and not has("O2"):
        tags.add("NAD(P)H:Q_oxidoreductase")
    if has("Q") and not has("NAD(P)H") and not has("cytc") and not has("O2"):
        tags.add("other_Q_reductase")
    if _is_nucleotide_carrier(rxn):
        tags.add("nucleotide_carrier")
    # NTP formation potential in a single compartment (kinases / ligases)
    if len(cmps) == 1 and has("NTP") and (has("NDP") or has("NMP")):
        tags.add("NTP_kinase/ligase")
    if len(cmps) == 1 and has("H2O") and (has("Pi") or has("PPi")):
        tags.add("phospho-hydrolase")
    return sorted(tags)


REDUCED_Q = {"cpd15291", "cpd11665", "cpd15561", "cpd25914", "cpd15499", "cpd11451", "cpd15353"}
OXIDIZED_Q = {"cpd15290", "cpd11669", "cpd15560", "cpd01351", "cpd15500", "cpd15352"}
_COUPLE_RANK = {"NAD": 3, "Q": 2, "cytc": 1, "O2": 0}   # electron donor strength


def redox_form(met):
    """(couple, 'red'|'ox') for ETC carriers, else None."""
    b = base_id(met)
    k = met_class(met)
    nl = (met.name or "").lower()
    if k == "NAD(P)H":
        return ("NAD", "red")
    if k == "NAD(P)":
        return ("NAD", "ox")
    if k == "O2":
        return ("O2", "ox")
    if k == "Q" or b in REDUCED_Q or b in OXIDIZED_Q:
        if b in REDUCED_Q or "quinol" in nl or nl in ("qh2",) or "reduced" in nl:
            return ("Q", "red")
        return ("Q", "ox")
    if k == "cytc":
        if b == "cpd00110" or "reduced" in nl or "ferro" in nl or "2+" in nl:
            return ("cytc", "red")
        return ("cytc", "ox")
    return None


def _etc_redox_direction(rxn, o2_consuming=True, cytc_rule=True):
    """Physiological direction of an electron-transfer reaction linking >= 2 of the couples
    NAD(P)H/NAD(P) > ubiquinol/ubiquinone > cyt c2+/c3+ > O2/H2O: the reduced form of the
    strongest donor couple present is consumed (and O2, if present, is consumed).
    Returns '>' / '<' or None."""
    forms = {}
    for m, c in rxn.metabolites.items():
        rf = redox_form(m)
        if rf:
            forms.setdefault(rf[0], []).append((rf[1], c))
    couples = set(forms)
    if couples == {"Q"} and len(reaction_compartments(rxn)) <= 2:
        # substrate:ubiquinone oxidoreductases (G3P-DH(FAD), ETF-QO, DHODH, formate:Q, proline
        # DH, ...) reduce the quinone; the reverse (ubiquinol reducing e.g. CO2 to formate) is
        # strongly uphill. Succinate:Q (SDH/FRD, near-isopotential) is left to CFCMM (reversible).
        bases = {base_id(m) for m in rxn.metabolites}
        if {"cpd00036", "cpd00106"} <= bases:
            return None
        if not any(base_id(m) in ETC_QUINONES for m in rxn.metabolites):
            return None
        ox_coef = sum(c for st, c in forms["Q"] if st == "ox")
        if ox_coef == 0:
            return None
        return ">" if ox_coef < 0 else "<"
    if couples == {"cytc"} and len(reaction_compartments(rxn)) <= 2 and cytc_rule:
        # integration round (verifier fix F5): substrate:cytochrome c oxidoreductases (flavocytochrome b2 / Cyb2
        # L-lactate:cyt c rxn00145, D-lactate:cyt c Dld-type, sulfite oxidase, ...) reduce cytochrome c; the reverse
        # (cyt c2+ reducing pyruvate, E0' cyt c +0.25 V vs pyruvate/lactate -0.19 V) is ~0.44 V uphill. Same logic as the
        # Q-only branch above. Only genuine couples (both cyt c forms present, e.g. not heme lyase) and no O2/H2O2/O2-
        # (cytochrome c peroxidase oxidises cyt c2+; left to the oxidant rule).
        sts = {st for st, _ in forms["cytc"]}
        if sts != {"red", "ox"} or any(base_id(m) in ("cpd00007", "cpd00025", "cpd00532") for m in rxn.metabolites):
            return None
        ox_coef = sum(c for st, c in forms["cytc"] if st == "ox")
        if ox_coef == 0:
            return None
        return ">" if ox_coef < 0 else "<"
    if len(couples) < 2:
        return None
    if "O2" in couples and not ({"Q", "cytc"} & couples) and "NAD" not in couples:
        return None
    if "O2" in couples and o2_consuming:
        # integration round (verifier fix, Pc minor item 'peroxisomal beta-oxidation stuck in reverse'): when O2 takes
        # part, the physiological direction is the O2-CONSUMING one (O2 reduction to H2O/H2O2 is far downhill), as this
        # docstring always stated. Round 2 picked the direction that consumes the strongest donor, which for
        # O2-consuming reactions that PRODUCE NAD(P)H (acyl-CoA oxidase lumps r-0407..r-0413_x0, rxn09471/2_x0:
        # acyl-CoA + O2 + NAD+ -> ... + H2O2 + NADH) set the O2-forming reverse direction.
        o2_coef = sum(c for st, c in forms["O2"])
        if o2_coef != 0:
            return ">" if o2_coef < 0 else "<"
    donor = max((c for c in couples if c != "O2"), key=lambda c: _COUPLE_RANK[c])
    red_coef = sum(c for st, c in forms[donor] if st == "red")
    if red_coef == 0:
        return None
    return ">" if red_coef < 0 else "<"


# --------------------------------------------------------------------------------------
# media
# --------------------------------------------------------------------------------------
def _exchange_for(model, cpd, compartment="e0"):
    rid = f"EX_{cpd}_{compartment}"
    if rid in model.reactions:
        return model.reactions.get_by_id(rid)
    mid = f"{cpd}_{compartment}"
    if mid in model.metabolites:
        met = model.metabolites.get_by_id(mid)
        for r in met.reactions:
            if r.boundary:
                return r
    return None


def apply_media(model, media, secretion=True, close_sinks=True, compartment="e0", add_missing=False):
    """Close every boundary reaction, then open the listed exchanges.

    media: {cpd_id: value} where value is a positive uptake (-> bounds (-v, 1000 or 0)) or a
           (lb, ub) tuple in cobra sign convention (negative = uptake).
    secretion: keep ub = 1000 on every exchange (KBase default: anything may be secreted).
    close_sinks: SK_/DM_ reactions set to (0, 0) (they are not part of the CFCMM convention).
    Returns {'opened': [...], 'missing': [...]}.
    """
    for r in model.boundary:
        if r.id.startswith("EX_") or (r in model.exchanges):
            r.bounds = (0, 1000 if secretion else 0)
        elif close_sinks:
            r.bounds = (0, 0)
    opened, missing = [], []
    for cpd, val in media.items():
        ex = _exchange_for(model, cpd, compartment)
        if ex is None and add_missing and f"{cpd}_{compartment}" in model.metabolites:
            ex = model.add_boundary(model.metabolites.get_by_id(f"{cpd}_{compartment}"), type="exchange")
        if ex is None:
            missing.append(cpd)
            continue
        if isinstance(val, (tuple, list)):
            lb, ub = val
        else:
            lb, ub = -float(val), 1000 if secretion else 0
        if ub < lb:
            raise ValueError(f"bad bounds for {cpd}: {lb},{ub}")
        ex.bounds = (lb, ub)
        opened.append(ex.id)
    return {"opened": opened, "missing": missing}


def atp_test_media(carbon=None, aerobic=True, uptake=1.0, base=None):
    """CFCMM-convention ATP-test medium: base ions open both ways (+-1000), carbon fixed at
    exactly `uptake` (lb = ub = -uptake), O2 +-1000 only when aerobic."""
    media = {c: (-1000, 1000) for c in (base or ATP_TEST_BASE)}
    if aerobic:
        media[O2] = (-1000, 1000)
    if carbon:
        media[carbon] = (-uptake, -uptake)
    return media


# --------------------------------------------------------------------------------------
# ATP objective and maintenance
# --------------------------------------------------------------------------------------
def _is_atp_hydrolysis(rxn, compartment="c0"):
    want = {ATP: -1, H2O: -1, ADP: 1, PI: 1, HPLUS: 1}
    got = {}
    for m, c in rxn.metabolites.items():
        if m.compartment != compartment:
            return 0
        got[base_id(m)] = c
    if got == want:
        return 1
    if got == {k: -v for k, v in want.items()}:
        return -1
    return 0


def find_or_add_atp_hydrolysis(model, compartment="c0", rxn_id="rxn00062_c0"):
    """Return (reaction, sign). Prefers rxn00062_c0; else any reaction with exactly
    ATP + H2O -> ADP + Pi + H+ in `compartment` (e.g. CFCMM 'bio1'); else adds rxn00062_c0.
    sign = +1 if forward flux is hydrolysis, -1 if the stored orientation is reversed."""
    if rxn_id in model.reactions:
        r = model.reactions.get_by_id(rxn_id)
        s = _is_atp_hydrolysis(r, compartment)
        if s:
            return r, s
    for r in model.reactions:
        s = _is_atp_hydrolysis(r, compartment)
        if s:
            return r, s
    mets = {}
    for cpd, coef in ((ATP, -1), (H2O, -1), (ADP, 1), (PI, 1), (HPLUS, 1)):
        mid = f"{cpd}_{compartment}"
        if mid not in model.metabolites:
            raise KeyError(f"{mid} missing; cannot build ATP hydrolysis")
        mets[model.metabolites.get_by_id(mid)] = coef
    r = Reaction(rxn_id, name="ATP phosphohydrolase (ATP-yield test objective)", lower_bound=0, upper_bound=1000)
    r.add_metabolites(mets)
    r.notes["added_by"] = "biot_model_tools.find_or_add_atp_hydrolysis"
    model.add_reactions([r])
    return r, 1


def relax_maintenance(model, exclude=()):
    """Set every forced flux to 0 (NGAM/ATPM-type lb>0 or ub<0). Returns list of changes.
    Call inside a `with model:` block for a reversible change."""
    changed = []
    for r in model.reactions:
        if r.boundary or r.id in exclude:
            continue
        if r.lower_bound > 0:
            changed.append((r.id, r.bounds))
            r.lower_bound = 0
        if r.upper_bound < 0:
            changed.append((r.id, r.bounds))
            r.upper_bound = 0
    return changed


# --------------------------------------------------------------------------------------
# ATP yield
# --------------------------------------------------------------------------------------
def _setup_atp_problem(model, carbon_cpd, aerobic, uptake, kos, extra_media=None, compartment="c0",
                       h_exchange=True):
    """Mutates model (call inside `with model:`). Returns (atp_rxn, sign, media_info).
    compartment (round 2): ATP hydrolysis is maximised in this compartment (default c0; a test reaction
    'rxn00062_<cmp>' is added inside the caller's context if the compartment has none).
    h_exchange (round 2): False closes the H+ exchange (both directions) instead of the CFCMM +-1000."""
    relax_maintenance(model)
    atp_rxn, sign = find_or_add_atp_hydrolysis(model, compartment=compartment,
                                               rxn_id="rxn00062_c0" if compartment == "c0" else f"rxn00062_{compartment}")
    atp_rxn.bounds = (0, 1000) if sign > 0 else (-1000, 0)
    # close biomass-like pseudo reactions; they are not part of the ATP test
    for r in model.reactions:
        if r is not atp_rxn and (r.id.startswith("bio") or "biomass" in (r.name or "").lower()):
            r.bounds = (0, 0)
    media = atp_test_media(carbon_cpd, aerobic, uptake)
    if not h_exchange:
        media.pop(HPLUS, None)
    if extra_media:
        media.update(extra_media)
    info = apply_media(model, media)
    if not h_exchange:
        ex = _exchange_for(model, HPLUS)
        if ex is not None:
            ex.bounds = (0, 0)
    for k in kos:
        if k in model.reactions:
            model.reactions.get_by_id(k).bounds = (0, 0)
    model.objective = model.problem.Objective(sign * atp_rxn.flux_expression, direction="max")
    return atp_rxn, sign, info


def _energy_flux_table(model, fluxes, top=25, tol=1e-6):
    rows = []
    for rid, v in fluxes.items():
        if abs(v) < tol:
            continue
        r = model.reactions.get_by_id(rid)
        tags = classify_energy_reaction(r)
        if not tags:
            continue
        rows.append({"reaction": rid, "flux": round(float(v), 4), "tags": ";".join(tags),
                     "name": (r.name or "")[:60], "kbase_id": r.notes.get("kbase_id", rid),
                     "equation": r.build_reaction_string()[:220]})
    rows.sort(key=lambda x: -abs(x["flux"]))
    return rows[:top]


def atp_yield(model, carbon_cpd=GLUCOSE, aerobic=True, uptake=1.0, kos=(), pfba=True,
              top=25, extra_media=None, cap=999.0, compartment="c0", h_exchange=True):
    """Max ATP hydrolysis (c0) per unit carbon uptake under the CFCMM ATP-test medium.

    Carbon uptake is fixed at exactly `uptake` (default 1). If that is infeasible (the substrate
    cannot be catabolized under the condition, e.g. acetate without O2), the uptake is relaxed
    to [0, uptake] and the yield is reported per unit actually consumed (0 if none), with
    status 'substrate_not_catabolized' (the paper's media bounds glucose/acetate 0..1).
    Values >= cap are flagged 'unbounded' (all fluxes are capped at 1000).
    """
    res = {"carbon": carbon_cpd, "aerobic": aerobic, "kos": ";".join(kos)}
    with model:
        atp_rxn, sign, info = _setup_atp_problem(model, carbon_cpd, aerobic, uptake, kos, extra_media,
                                                 compartment=compartment, h_exchange=h_exchange)
        res["missing_media"] = ";".join(info["missing"])
        if carbon_cpd and carbon_cpd in info["missing"]:
            res.update(status="no_exchange_for_carbon", atp=float("nan"), yield_=float("nan"))
            return res
        sol = model.optimize()
        status = sol.status
        used_uptake = uptake if carbon_cpd else 0.0
        if status != "optimal" and carbon_cpd:
            ex = _exchange_for(model, carbon_cpd)
            ex.bounds = (-uptake, 0)
            sol = model.optimize()
            status = "substrate_not_catabolized" if sol.status == "optimal" else sol.status
            if sol.status == "optimal":
                used_uptake = -sol.fluxes[ex.id]
                if used_uptake > 1e-9:
                    status = "partial_uptake"
        if sol.status != "optimal":
            res.update(status=status, atp=float("nan"), yield_=float("nan"))
            return res
        atp = sign * sol.fluxes[atp_rxn.id]
        res["atp"] = round(float(atp), 6)
        if carbon_cpd:
            res["yield_"] = round(float(atp / used_uptake), 6) if used_uptake > 1e-9 else 0.0
        else:
            res["yield_"] = res["atp"]
        res["status"] = "unbounded(capped)" if atp >= cap else status
        res["atp_reaction"] = atp_rxn.id
        fluxes = sol.fluxes
        if pfba and res["status"] in ("optimal",) and atp > 1e-9:
            try:
                # parsimonious solution at the optimum (for reporting which routes carry flux)
                pf = cobra.flux_analysis.pfba(model, fraction_of_optimum=0.9999)
                fluxes = pf.fluxes
            except Exception as e:  # pragma: no cover
                logger.warning("pFBA failed: %s", e)
        res["exchanges"] = ";".join(f"{r.id}:{round(float(fluxes[r.id]), 4)}" for r in model.boundary
                                    if abs(fluxes[r.id]) > 1e-6)
        res["C_balance"], res["unknown_formula_exchanges"] = carbon_balance(model, fluxes)
        res["energy_fluxes"] = _energy_flux_table(model, fluxes, top=top)
        res["_fluxes"] = fluxes
    return res


def carbon_balance(model, fluxes, tol=1e-6):
    """C atoms taken up minus C atoms secreted over boundary reactions (0 for a balanced run;
    < 0 means carbon was created inside the network). Exchanges whose metabolite has no usable
    formula are listed separately (their carbon cannot be counted)."""
    c_in, c_out, unknown = 0.0, 0.0, []
    for r in model.boundary:
        v = fluxes[r.id]
        if abs(v) < tol:
            continue
        met = list(r.metabolites)[0]
        f = met.formula or ""
        if not f or "*" in f:
            unknown.append(met.id)
            continue
        n = met.elements.get("C", 0)
        if v < 0:
            c_in += -v * n
        else:
            c_out += v * n
    return round(c_in - c_out, 4) + 0.0, ";".join(unknown)   # + 0.0: no signed zero in tables


def run_atp_matrix(model, conditions=None, kos=(), label="", variants=None, keep_fluxes=False):
    """Run the ATP-yield matrix. variants: {name: {'kos': [...], 'add': [Reaction,...]}} applied
    on top of every condition (names are suffixed to the condition label).
    Returns (rows, details) - rows are flat dicts (TSV-ready), details keep energy flux tables."""
    conditions = conditions or DEFAULT_CONDITIONS
    variants = variants or {"": {"kos": [], "add": []}}
    rows, details = [], []
    for vname, v in variants.items():
        with model:
            if v.get("add"):
                model.add_reactions([r.copy() for r in v["add"] if r.id not in model.reactions])
            for cond, carbon, aerobic in conditions:
                r = atp_yield(model, carbon, aerobic, kos=list(kos) + list(v.get("kos", [])))
                row = {"model": label or model.id, "variant": vname or "base", "condition": cond,
                       "carbon": carbon or "none", "aerobic": aerobic, "ATP_per_carbon": r.get("yield_"),
                       "status": r.get("status"), "flag": flag_yield(cond, r.get("yield_"), r.get("status")),
                       "C_in_minus_out": r.get("C_balance"), "unknown_formula_secreted": r.get("unknown_formula_exchanges", ""),
                       "kos": r.get("kos"), "exchanges": r.get("exchanges", "")}
                rows.append(row)
                d = dict(row)
                d["energy_fluxes"] = r.get("energy_fluxes", [])
                if keep_fluxes:
                    d["fluxes"] = r.get("_fluxes")
                details.append(d)
    return rows, details


def flag_yield(condition, value, status=None, aerobic_max=30.0, anaerobic_max=4.0, tol=1e-6):
    if value is None or value != value:
        return "no_solution"
    if status and status.startswith("unbounded"):
        return "ARTIFACT:unbounded"
    if condition.startswith("no_carbon"):
        return "ARTIFACT:ATP_from_nothing" if value > tol else "ok"
    if "anaerobic" in condition:
        return f"ARTIFACT:>{anaerobic_max:g}_anaerobic" if value > anaerobic_max + tol else "ok"
    if condition.startswith("glucose") and value > aerobic_max + tol:
        return f"ARTIFACT:>{aerobic_max:g}_aerobic"
    if condition.startswith("acetate") and value > 8.25 + 0.5:
        return "ARTIFACT:>8.25_acetate"
    return "ok"


# --------------------------------------------------------------------------------------
# respiration inventory
# --------------------------------------------------------------------------------------
def respiration_inventory(model):
    """Every reaction with an energy-metabolism tag relevant to the ETC graft."""
    keep = {"H+-ATPase/ATP_synthase", "terminal_oxidase", "Q:cytc_reductase(CIII-like)",
            "NAD(P)H:Q_oxidoreductase", "other_Q_reductase", "nucleotide_carrier", "O2+quinone(other)"}
    rows = []
    for r in model.reactions:
        tags = classify_energy_reaction(r)
        if keep & set(tags) or ("H+_translocating" in tags and any(
                met_class(m) in ("NAD(P)H", "Q", "cytc") for m in r.metabolites)):
            rows.append({"reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id),
                         "compartments": ",".join(sorted(reaction_compartments(r))),
                         "tags": ";".join(tags), "H+_net_by_cmp": json.dumps(proton_translocation(r)),
                         "bounds": str(r.bounds), "gpr": r.gene_reaction_rule[:120],
                         "equation": r.build_reaction_string()[:240]})
    return rows


def quinone_inventory(model):
    rows = []
    for m in model.metabolites:
        if met_class(m) in ("Q", "cytc") or base_id(m) in ETC_QUINONES:
            rows.append({"metabolite": m.id, "name": m.name, "class": met_class(m),
                         "compartment": m.compartment, "n_reactions": len(m.reactions),
                         "reactions": ";".join(sorted(r.id for r in m.reactions))[:400]})
    return sorted(rows, key=lambda x: (x["compartment"], x["metabolite"]))


# --------------------------------------------------------------------------------------
# direction restoration
# --------------------------------------------------------------------------------------
_MSDB_CACHE = {}


def load_modelseed_reactions(db_dir=MSDB_DIR):
    """{rxn_id: {'rev': '>'|'<'|'='|'?', 'obsolete': '0'/'1', 'stoich': {(cpd, idx): coef}}}"""
    if "rxn" in _MSDB_CACHE:
        return _MSDB_CACHE["rxn"]
    csv.field_size_limit(10 ** 9)
    out = {}
    for f in sorted([f for f in glob.glob(os.path.join(db_dir, "reaction_*.tsv")) if re.search(r"reaction_\d+\.tsv$", f)]):
        with open(f) as fh:
            rd = csv.reader(fh, delimiter="\t")
            hdr = next(rd)
            ix = {h: i for i, h in enumerate(hdr)}
            for row in rd:
                if not row:
                    continue
                get = lambda k: row[ix[k]] if ix[k] < len(row) else ""
                st = {}
                for term in get("stoichiometry").split(";"):
                    p = term.split(":")
                    if len(p) >= 3:
                        try:
                            st[(p[1], p[2])] = st.get((p[1], p[2]), 0) + float(p[0])
                        except ValueError:
                            pass
                out[row[0]] = {"rev": get("reversibility"), "obsolete": get("is_obsolete"), "stoich": st,
                               # integration round (verifier fix F1): EC numbers and name, used by the hydrolysis guard
                               "ec": sorted({e for e in (get("ec_numbers") if "ec_numbers" in ix else "").split("|")
                                             if re.match(r"^\d+\.", e)}),
                               "name": get("name") if "name" in ix else ""}
    _MSDB_CACHE["rxn"] = out
    return out


def load_template_directions(ref="12998/5/7"):
    """{template_rxn_id (e.g. rxn00062_c): (direction, {templatecompcompound_id: coef})}"""
    d = fetch_kbase_object(ref)
    out = {}
    for r in d["data"]["reactions"]:
        st = {x["templatecompcompound_ref"].split("/")[-1]: x["coefficient"] for x in r["templateReactionReagents"]}
        out[r["id"]] = (r["direction"], st)
    return out


def _orientation_vs_db(rxn, db_stoich, h2o_tolerant=True):
    """+1 same orientation as ModelSEED DB, -1 reversed, 0 undetermined/mismatch.
    h2o_tolerant (integration round, verifier fix F3; default ON): when the exact species-set match fails, retry with
    H2O ignored on both sides as well as H+ (template/draft copies that differ from the DB only in water, e.g. rxn30701
    HMG-CoA synthase, rxn34008 sulfite reductase; same rule as integration/cc cc_full_lib._orient_h2o_tolerant). Every
    other species must still match exactly."""
    o = _orientation_vs_db_exact(rxn, db_stoich, ignore=(HPLUS,))
    if o == 0 and h2o_tolerant:
        o = _orientation_vs_db_exact(rxn, db_stoich, ignore=(HPLUS, H2O))
    return o


def _orientation_vs_db_exact(rxn, db_stoich, ignore=None):
    """The round-2 exact matcher (species sets equal after removing `ignore` base ids; default H+ only)."""
    ignore = tuple(ignore) if ignore else (HPLUS,)
    cmps = sorted(reaction_compartments(rxn))
    # map DB compartment index -> model compartment: '0' -> c0 if present else the first
    primary = "c0" if "c0" in cmps else cmps[0]
    others = [c for c in cmps if c != primary]
    idx_map = {"0": primary}
    if others:
        idx_map["1"] = others[0]
    if len(others) > 1:
        idx_map["2"] = others[1]
    votes = []
    db_keys = set()
    for (cpd, idx), coef in db_stoich.items():
        if cpd in ignore:
            continue
        cmp_id = idx_map.get(idx)
        if cmp_id is None:
            return 0
        mid = f"{cpd}_{cmp_id}"
        db_keys.add(mid)
        mc = None
        for m, c in rxn.metabolites.items():
            if m.id == mid:
                mc = c
        if mc is None:
            continue
        votes.append(1 if (mc > 0) == (coef > 0) else -1)
    model_keys = {m.id for m in rxn.metabolites if base_id(m) not in ignore}
    if not votes or model_keys != db_keys:
        return 0
    if all(v == 1 for v in votes):
        return 1
    if all(v == -1 for v in votes):
        return -1
    return 0


def _orientation_vs_template(rxn, tpl_stoich):
    votes = []
    tkeys = set()
    for tcc, coef in tpl_stoich.items():
        cpd, c = tcc.rsplit("_", 1)
        if cpd == HPLUS:
            continue
        mid = f"{cpd}_{c}0"
        tkeys.add(mid)
        mc = rxn.metabolites.get(rxn.model.metabolites.get_by_id(mid)) if mid in rxn.model.metabolites else None
        if mc is None:
            continue
        votes.append(1 if (mc > 0) == (coef > 0) else -1)
    mkeys = {m.id for m in rxn.metabolites if base_id(m) != HPLUS}
    if not votes or mkeys != tkeys:
        return 0
    if all(v == 1 for v in votes):
        return 1
    if all(v == -1 for v in votes):
        return -1
    return 0


def _set_dir(rxn, direction):
    """direction: '>' forward only, '<' reverse only, '=' reversible."""
    if direction == ">":
        rxn.bounds = (0, 1000)
    elif direction == "<":
        rxn.bounds = (-1000, 0)
    else:
        rxn.bounds = (-1000, 1000)


def _flip(d):
    return {">": "<", "<": ">"}.get(d, d)


def _is_mito_atp_synthase(rxn):
    """F1Fo-like: ATP, ADP and Pi all in m0 (none in c0) and H+ translocated c0 <-> m0.
    (Excludes the ADP/ATP carrier, which has nucleotides on both sides and no Pi.)"""
    ht = proton_translocation(rxn)
    if not ht or not ({"c0", "m0"} <= set(ht)):
        return False
    if any(met_class(m) in ("NTP", "NDP") and m.compartment != "m0" for m in rxn.metabolites):
        return False
    return (_coef_by_class(rxn, "NTP", "m0") != 0 and _coef_by_class(rxn, "NDP", "m0") != 0
            and _coef_by_class(rxn, "Pi", "m0") != 0)


HIGH_ENERGY_PRODUCTS = {"cpd00196", "cpd00203", "cpd00146", "cpd00061", "cpd00038", "cpd00002"}


def _general_hydrolysis_direction(rxn):
    """Hydrolase pattern (glycosidases, esterases, amidases, peptidases, thioesterases):
    single compartment; in the hydrolysis orientation the substrates are H2O plus exactly ONE
    other compound and there are >= 2 product molecules (excluding H+/H2O); no redox carriers,
    no NTP/high-energy products. Reverse (condensation in water) is thermodynamically uphill."""
    if len(reaction_compartments(rxn)) != 1:
        return None
    if any(redox_form(m) for m in rxn.metabolites):
        return None
    # exclude oxygen / peroxide chemistry (peroxidases, oxidases, catalase): not hydrolyses
    if any(base_id(m) in ("cpd00025", "cpd00007", "cpd00532") or met_class(m) == "O2" for m in rxn.metabolites):
        return None
    if abs(_coef_by_class(rxn, "H2O")) != 1:
        return None
    for sgn, d in ((1, ">"), (-1, "<")):
        subs = [(m, c) for m, c in rxn.metabolites.items() if sgn * c < 0 and met_class(m) != "H"]
        prods = [(m, c) for m, c in rxn.metabolites.items() if sgn * c > 0 and met_class(m) not in ("H", "H2O")]
        if not any(met_class(m) == "H2O" for m, _ in subs):
            continue
        others = [m for m, _ in subs if met_class(m) != "H2O"]
        if len(others) != 1:
            continue
        n_prod = sum(abs(c) for _, c in prods)
        if n_prod < 2 - 1e-9:
            continue
        if any(met_class(m) == "NTP" or base_id(m) in HIGH_ENERGY_PRODUCTS for m, _ in prods):
            continue
        return d
    return None


def _hydrolysis_direction(rxn):
    """Pure phospho-hydrolysis in one compartment: in the hydrolysis orientation the substrates
    are H2O plus exactly ONE other compound (H+ ignored) and the products contain Pi or PPi but
    no NTP / acyl-phosphate / enol-phosphate. Returns '>' or '<' (hydrolysis direction in the
    stored orientation) or None. (Excludes e.g. phosphoketolase and glycine reductase.)"""
    if len(reaction_compartments(rxn)) != 1:
        return None
    for sgn, d in ((1, ">"), (-1, "<")):
        subs = [m for m, c in rxn.metabolites.items() if sgn * c < 0 and met_class(m) != "H"]
        prods = [m for m, c in rxn.metabolites.items() if sgn * c > 0 and met_class(m) != "H"]
        if not any(met_class(m) == "H2O" for m in subs):
            continue
        others = [m for m in subs if met_class(m) != "H2O"]
        if len(others) != 1:
            continue
        if not any(met_class(m) in ("Pi", "PPi") for m in prods):
            continue
        if any(met_class(m) == "NTP" or base_id(m) in HIGH_ENERGY_PRODUCTS for m in prods):
            continue
        return d
    return None


def _adenylation_direction(rxn):
    """Single-compartment ATP -> AMP + PPi coupled reactions (ligases, adenylating reductases
    such as alpha-aminoadipate reductase, acyl-CoA synthetases): irreversible in the ATP-consuming
    direction (PPi hydrolysis pulls them in vivo). PPDK-type reactions (with Pi) are excluded."""
    if len(reaction_compartments(rxn)) != 1:
        return None
    a = sum(c for m, c in rxn.metabolites.items() if base_id(m) == ATP)
    amp = sum(c for m, c in rxn.metabolites.items() if base_id(m) == "cpd00018")
    ppi = _coef_by_class(rxn, "PPi")
    if a == 0 or amp == 0 or ppi == 0 or _coef_by_class(rxn, "Pi") != 0:
        return None
    if (a < 0 and amp > 0 and ppi > 0):
        return ">"
    if (a > 0 and amp < 0 and ppi < 0):
        return "<"
    return None


def _atp_coupled_transport_direction(rxn):
    """For multi-compartment NTP->NDP+Pi coupled reactions (P/V-type H+-ATPases, ABC
    transporters): orientation in which NTP is consumed."""
    if len(reaction_compartments(rxn)) < 2:
        return None
    ntp = _coef_by_class(rxn, "NTP")
    ndp = _coef_by_class(rxn, "NDP")
    pi = _coef_by_class(rxn, "Pi")
    if ntp == 0 or ndp == 0 or pi == 0 or (ntp > 0) == (ndp > 0):
        return None
    return ">" if ntp < 0 else "<"


def cfcmm_directions(cfcmm_model):
    """{rxn_id: (lb, ub, {met_id: coef})} from the CFCMM core model (directions stored correctly
    there: 98 '>', 16 '<', 100 '=')."""
    return {r.id: (r.lower_bound, r.upper_bound, {m.id: c for m, c in r.metabolites.items()})
            for r in cfcmm_model.reactions if not r.boundary and not r.id.startswith("bio")}


def _orientation_vs_stoich(rxn, ref_stoich):
    """+1 / -1 / 0 comparing rxn with a {met_id: coef} reference (H+ ignored; sets must match)."""
    mk = {m.id: c for m, c in rxn.metabolites.items() if base_id(m) != HPLUS}
    rk = {k: v for k, v in ref_stoich.items() if k.rsplit("_", 1)[0] != HPLUS}
    if set(mk) != set(rk) or not mk:
        return 0
    votes = {1 if (mk[k] > 0) == (rk[k] > 0) else -1 for k in mk}
    return votes.pop() if len(votes) == 1 else 0


# integration round (verifier fix F1): guard on the hydrolysis rules ------------------------------------------------
# The round-2 'hydrolysis_rule:general_hydrolase' (H2O + one substrate -> >= 2 products => hydrolysis direction) also
# matched water-RELEASING condensations catalysed by synthases / hydro-lyases whose ModelSEED direction is '=' (found by
# the C. churrovis verifier: cystathionine beta-synthase rxn00953 / r-0338 / r910, EC 4.2.1.22; dihydropteroate synthase
# rxn02200, EC 2.5.1.15) or '>' (tryptophan synthase rxn00474, EC 4.2.1.20), and set them to the hydrolysis (backwards)
# direction. A hydrolysis-shaped equation is not evidence of direction when the enzyme is a condensing one. The guard:
#   1. EC evidence of the reaction itself (ModelSEED DB ec_numbers of its rxn id; else the model annotation 'ec-code');
#      only if there is none, the KOfam EC of its GPR genes (gene_ec, optional, organism-specific).
#      If no EC is in class 3 (hydrolases) and at least one EC is a CONDENSING class - 4.2.1.- hydro-lyases (C-O bond
#      formed with release of water: CBS, tryptophan synthase, ...) or 2.5.1.- alkyl/aryl transferases (DHPS-type
#      condensations) - the rule is NOT applied.
#      Other non-hydrolase ECs keep the rule: the enumeration on both full-gene drafts (hydrolysis_rule_audit.py) shows
#      that lyases such as cystathionine gamma-lyase 4.4.1.1 or threonine synthase 4.2.3.1 really run in the
#      water-consuming direction, and that KOfam gene ECs on custom MetaCyc reactions are often the wrong activity of a
#      multifunctional gene (Vip1 2.7.4.24 on the PP-InsP phosphatase steps; FAS 2.3.1.86 on acyl-ACP thioesterase steps).
#   2. no EC evidence at all: the Fungi-template direction ('>'/'<', orientation-checked) or the ModelSEED DB direction
#      ('>'/'<', orientation-checked, H2O-tolerant) pointing the CONDENSATION way -> rule NOT applied.
#   A class-3 EC keeps the rule (hydrolases) whatever the template/DB says (e.g. guanine deaminase rxn01225 3.5.4.3,
#   DB '<' is wrong). A reaction the guard releases falls through to the next layers (template, MetaCyc token, DB),
#   i.e. it is not forced into the condensation direction here.
CONDENSING_EC_PREFIXES = ("4.2.1.", "2.5.1.")


def load_kofam_gene_ec(gene_ko_tsv):
    """{gene: set(full or partial EC)} from a full_annotation/pfam_kofam/results/gene_ko_<org>.tsv (assigned KOs only;
    EC parsed from the KO definition '[EC:a.b.c.d ...]')."""
    out = {}
    with open(gene_ko_tsv) as fh:
        rows = csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        for r in rows:
            mm = re.search(r"\[EC:([^\]]+)\]", r.get("definition", "") or "")
            if mm:
                out.setdefault(r["gene_id"], set()).update(e for e in mm.group(1).split() if re.match(r"^\d+\.", e))
    return out


def reaction_ec_evidence(rxn, db=None, gene_ec=None):
    """(sorted ECs, source) for a model reaction: ModelSEED DB ec_numbers of its rxn id, else the model annotation
    'ec-code', else the KOfam ECs of its GPR genes (gene_ec), else ([], '')."""
    b = rxn.id.rsplit("_", 1)[0]
    if db and b.startswith("rxn") and b in db and db[b].get("ec"):
        return sorted(db[b]["ec"]), "modelseed_db"
    ann = rxn.annotation.get("ec-code") if hasattr(rxn, "annotation") else None
    if ann:
        ecs = sorted({e for e in ([ann] if isinstance(ann, str) else ann) if re.match(r"^\d+\.", str(e))})
        if ecs:
            return ecs, "model_annotation"
    if gene_ec:
        ecs = sorted({e for g in rxn.genes for e in gene_ec.get(g.id, ())})
        if ecs:
            return ecs, "kofam_gene"
    return [], ""


def _hydrolysis_guard(rxn, d, db, template, gene_ec):
    """(apply: bool, evidence: str) for a hydrolysis-rule direction d ('>'/'<') proposed for rxn."""
    ecs, src = reaction_ec_evidence(rxn, db, gene_ec)
    if ecs:
        if any(e.startswith("3.") for e in ecs):
            return True, f"EC class 3 (hydrolase) [{src}: {','.join(ecs)}]"
        if any(e.startswith(CONDENSING_EC_PREFIXES) for e in ecs):
            return False, f"condensing enzyme (EC {','.join(ecs)} [{src}]); rule not applied"
        return True, f"non-hydrolase, non-condensing EC {','.join(ecs)} [{src}]: rule kept"
    cond = _flip(d)
    b = rxn.id.rsplit("_", 1)[0]
    if template is not None and b.startswith("rxn"):
        tid = b + "_" + rxn.id.rsplit("_", 1)[-1][0]
        if tid in template and template[tid][0] in (">", "<"):
            o = _orientation_vs_template(rxn, template[tid][1])
            if o and (template[tid][0] if o == 1 else _flip(template[tid][0])) == cond:
                return False, f"no EC; Fungi template '{template[tid][0]}' = condensation direction; rule not applied"
    if db and b in db and db[b]["rev"] in (">", "<"):
        o = _orientation_vs_db(rxn, db[b]["stoich"])
        if o and (db[b]["rev"] if o == 1 else _flip(db[b]["rev"])) == cond:
            return False, f"no EC; ModelSEED DB '{db[b]['rev']}' = condensation direction; rule not applied"
    return True, "no EC evidence; no template/DB evidence against hydrolysis"


# integration round (verifier fix F2): oxidant rule, shared by the Pc and Cc chains ---------------------------------
# (moved here from integration/cc/cc_full_lib.py, logic unchanged; cc_full_lib.oxidant_direction delegates here)
OXIDANT_CPDS = ("cpd00007", "cpd00025", "cpd00532")     # O2, H2O2, superoxide


def oxidant_direction(r):
    """Allowed sign (+1 stored-forward, -1 stored-reverse) for a reaction whose chemistry involves O2, H2O2 or
    superoxide, or None (not applicable / pure transport).
      - catalase / SOD (no species other than O2, H2O2, O2-, H2O, H+): the O2-producing direction
        (2 H2O2 -> O2 + 2 H2O; 2 O2- + 2 H+ -> O2 + H2O2);
      - O2 present: the O2-consuming direction (oxidases, oxygenases, hydroxylases);
      - H2O2 / O2- without O2: the peroxide/superoxide-consuming direction (peroxidases, peroxiredoxins).
    Reduction of O2 or H2O2 by an organic, thiol or NAD(P)H donor has dG'0 far below -50 kJ/mol; the reverse
    (oxidant made from water or a reduced product) is never physiological."""
    by, cmps = {}, {}
    for m, c in r.metabolites.items():
        b = base_id(m)
        by[b] = by.get(b, 0.0) + c
        cmps.setdefault(b, set()).add(m.compartment)
    present = [x for x in OXIDANT_CPDS if x in by]
    if not present:
        return None
    if all(abs(by[x]) < 1e-12 and len(cmps[x]) > 1 for x in present):
        return None
    others = [b for b in by if b not in OXIDANT_CPDS + (H2O, HPLUS) and abs(by[b]) > 1e-12]
    o2, rest = OXIDANT_CPDS[0], OXIDANT_CPDS[1:]
    if not others:
        if o2 in by and abs(by[o2]) > 1e-12:
            return 1 if by[o2] > 0 else -1
        return None
    # integration round (Pc dry run): O2 and H2O2/O2- on OPPOSITE sides with an organic species (rxn09566 'pyridoxal
    # oxidase' 2 H2O + 0.5 O2 + NH3 + pyridoxal <=> 2 H2O2 + pyridoxamine, DB '<'): decide by oxidising equivalents
    # (electrons accepted on reduction to water: O2 4, H2O2 2, O2- 3). The allowed direction consumes net oxidising
    # equivalents; the forward of rxn09566 would make 4 equivalents of H2O2 from 2 of O2 while REDUCING pyridoxal, i.e.
    # oxidise water. For every reaction where O2 is consumed and at most 2 H2O2 per O2 are formed (all oxidases) this
    # gives the same answer as the O2-consuming clause below.
    eq = 4.0 * by.get(o2, 0.0) + 2.0 * by.get(rest[0], 0.0) + 3.0 * by.get(rest[1], 0.0)
    if o2 in by and abs(by[o2]) > 1e-12 and any(x in by and abs(by[x]) > 1e-12 and by[x] * by[o2] < 0 for x in rest) \
            and abs(eq) > 1e-9:
        return 1 if eq < 0 else -1
    if o2 in by and abs(by[o2]) > 1e-12:
        return 1 if by[o2] < 0 else -1
    for x in rest:
        if x in by and abs(by[x]) > 1e-12:
            return 1 if by[x] < 0 else -1
    return None


def hydrolysis_rule_direction(r, gene_ec=None):
    """+1/-1 = the hydrolysis direction (stored orientation) of a reaction matched by restore_directions' hydrolysis rules
    AND kept by _hydrolysis_guard (DB / annotation / KOfam-gene EC; DB direction when no EC), else None. Integration
    round 2: the same rule is applied to reactions that do not pass through restore_directions - V1 additions and the
    MSGapfill candidate pool / integrated gapfill reactions of both chains. Found after the F1-F5 rerun: the Pc s6 gapfill
    added SAM hydrolase rxn00125 (EC 3.3.1.2, DB '?') in REVERSE (MTA + homoserine -> SAM, a sulfonium made without ATP),
    and the Cc gapfill added rxf00051 (pyruvate + Hcy + NH4+ -> cystathionine, reverse beta-elimination) and ACC deaminase
    rxn00738 (EC 3.5.99.7) in reverse."""
    if r.boundary:
        return None
    d = _hydrolysis_direction(r) or _general_hydrolysis_direction(r)
    if not d:
        return None
    ok, _ = _hydrolysis_guard(r, d, load_modelseed_reactions(), None, gene_ec)
    if not ok:
        return None
    return 1 if d == ">" else -1


def carboxylase_direction(r):
    """+1/-1 = the ATP-consuming direction of a single-compartment ATP-dependent carboxylation (ATP + HCO3-/CO2 + X ->
    ADP + Pi + X-COO-: biotin-dependent pyruvate carboxylase rxn00250 / rxn11274, acetyl-, propionyl-, methylcrotonyl-CoA
    carboxylase, urea carboxylase, carbamoyl-phosphate synthetase, PurK), else None. Moved here from
    integration/cc/cc_full_lib.py (integration round 2) and extended from HCO3- (cpd00242) to CO2 (cpd00011) as the carbon
    donor (rxn11274 'pyruvate carboxylase' is written with CO2 + H2O). The carboxy-biotin / carboxy-phosphate step is
    driven by ATP hydrolysis; ATP synthesis by decarboxylation is not an activity of these enzymes. Found in the Pc chain
    after the F1-F5 fixes: cytosolic rxn11274 forward + mitochondrial rxn00250 in REVERSE (OAA + ADP + Pi -> pyruvate + ATP
    + HCO3-) moved pyruvate into m0 through malate without the H+ cost of the carrier (glucose aerobic 31 > CFCMM 30).
    PEPCK (no Pi) is not matched."""
    if r.boundary or len({m.compartment for m in r.metabolites}) != 1:
        return None
    by = {}
    for m, c in r.metabolites.items():
        by[base_id(m)] = by.get(base_id(m), 0.0) + c
    if not all(k in by for k in ("cpd00002", "cpd00008", "cpd00009")):
        return None
    cdon = "cpd00242" if "cpd00242" in by else ("cpd00011" if "cpd00011" in by else None)
    if cdon is None:
        return None
    if by["cpd00002"] * by[cdon] <= 0 or by["cpd00002"] * by["cpd00008"] >= 0:
        return None
    return 1 if by["cpd00002"] < 0 else -1


def apply_carboxylase_rule(model, stage, only_ids=None):
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if only_ids is not None and r.id not in only_ids:
            continue
        sgn = carboxylase_direction(r)
        if sgn is None:
            continue
        before = tuple(r.bounds)
        nb = (max(r.lower_bound, 0.0), r.upper_bound) if sgn > 0 else (r.lower_bound, min(r.upper_bound, 0.0))
        if nb != before and nb[0] >= nb[1] and before != (0, 0):
            nb = (0.0, 1000.0) if sgn > 0 else (-1000.0, 0.0)
        if nb != before:
            r.bounds = nb
            _note_append(r, "carboxylase_rule", f"{stage}: {before}->{nb}")
        rows.append({"stage": stage, "reaction": r.id, "rule": "ATP-dependent carboxylase: ATP-consuming direction",
                     "bounds_before": str(before), "bounds_after": str(r.bounds),
                     "action": "restricted" if nb != before else "already_carboxylating",
                     "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    return rows


def apply_oxidant_rule(model, stage, only_ids=None, protect=(), db_direction_fn=None):
    """Restrict every non-boundary reaction with O2/H2O2/superoxide chemistry to its oxidant_direction (a reaction an
    earlier layer had set to the oxidant-FORMING direction only is set to the oxidant-consuming one; flagged
    'conflict_oxidant_rule_overrides'). Returns log rows (one per applicable reaction)."""
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if r.boundary or r.id.startswith("bio") or r.id in protect or (only_ids is not None and r.id not in only_ids):
            continue
        s_ = oxidant_direction(r)
        if s_ is None:
            continue
        before = tuple(r.bounds)
        nb = (max(r.lower_bound, 0.0), r.upper_bound) if s_ > 0 else (r.lower_bound, min(r.upper_bound, 0.0))
        action = "already_oxidant_consuming" if nb == before else "restricted_oxidant_consuming"
        if nb != before and nb[0] >= nb[1]:
            nb = (0.0, 1000.0) if s_ > 0 else (-1000.0, 0.0)
            action = "conflict_oxidant_rule_overrides(earlier layer allowed only the oxidant-forming direction)"
        if nb != before:
            r.bounds = nb
            old = r.notes.get("oxidant_rule", "")
            r.notes["oxidant_rule"] = (old + " | " if old else "") + f"{stage}: {before}->{nb}"
        rows.append({"stage": stage, "reaction": r.id, "allowed_sign": s_, "bounds_before": str(before),
                     "bounds_after": str(r.bounds), "action": action,
                     "db_direction": db_direction_fn(r) if db_direction_fn else "",
                     "gpr": r.gene_reaction_rule[:100], "name": (r.name or "")[:70],
                     "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    return rows


# integration round (verifier fixes F1/F3): ModelSEED-DB direction enforcement and direction corrections, shared by the
# Pc and Cc chains (moved from integration/cc/cc_full_lib.py; that module now imports these tables).
DB_DIRECTION_WHITELIST = {
    "rxn01022": "MTAP 5'-methylthioadenosine phosphorylase: DB '<' is the reverse of methionine salvage; set to MTA "
                "phosphorolysis by DIRECTION_CORRECTIONS (integration round 2).",
    # integration round (Pc verifier, minor item 'anti-DB fluxes'): shared entries added with justification
    "rxn03063": "ERG6 sterol C24-methyltransferase: DB '<' (methyl transfer back to SAH) is wrong; set to the SAM-consuming "
                "direction by DIRECTION_CORRECTIONS.",
    "rxn31087": "succinyl-CoA synthetase (ADP-forming, EC 6.2.1.5): DB '<' (succinyl-CoA synthesis only) is wrong for the TCA "
                "cycle: SCS operates near equilibrium (dG'0 ~ +3 kJ/mol) and runs succinyl-CoA -> succinate + ATP in respiring "
                "mitochondria (substrate-level phosphorylation); the DB entry rxn00285 for the same activity is '='.",
    # base id: justification (DB direction known to be wrong / not applicable; reaction kept as the earlier
    # layers set it). Start: round-1 findings (atp_harness README, 'ModelSEED DB reversibility is NOT applied
    # globally'). Any addition needs a biochemical justification written here.
    "rxn00781": "GAPDH (NAD, phosphorylating). DB '<' (gluconeogenic only) is wrong: GAPDH operates near equilibrium "
                "(dG'0 ~ +6 kJ/mol, coupled to PGK) and runs glycolytically in every fermenting fungus; enforcing '<' blocks "
                "glycolysis (round-1 finding).",
    "rxn00288": "succinate dehydrogenase / fumarate reductase (FAD). DB '<' (fumarate -> succinate only). Physiologically "
                "reversible (SDH in respiring cells, FRD in anaerobes); round-1 finding (enforcing it blocks the TCA cycle "
                "of aerobes). In Caecom1 the reduction direction is the relevant one, so the whitelist only keeps the "
                "oxidative direction available as in the draft.",
    "rxn00616": "FAD-dependent glycerol-3-phosphate dehydrogenase. DB '<' (DHAP reduction by FADH2) is the reverse of the "
                "physiological G3P oxidation (Gut2/G3PDH-shuttle); round-1 finding.",
    "rxn01225": "guanine deaminase (EC 3.5.4.3, guanine + H2O -> xanthine + NH3). DB '<' (guanine synthesis from xanthine + "
                "NH3) is the reverse of the only known activity of the enzyme: hydrolytic deamination in purine catabolism is "
                "irreversible in vivo. Found in this chain as a DB-vs-hydrolysis-rule conflict (s1); kept in the deaminating "
                "direction set by the hydrolysis rule.",
    "rxn16350": "electron-bifurcating [FeFe]-hydrogenase NADH + 2 Fd(red) -> 2 H2 (HydABC). The DB field is '?', listed "
                "here only for documentation: the module sets the H2-EVOLVING direction (fermentative H2 production in "
                "anaerobic fungi), which is the reverse of the DB-written H2-oxidising orientation.",
    # added by the adversarial verification (2026-11-13): found once db_direction resolved H2O-differing stoichiometries
    "rxn34008": "sulfite reductase (NADPH), EC 1.8.1.2: 3 NADPH + sulfite -> H2S + 3 NADP+ + 3 H2O. DB '<' (H2S oxidation "
                "by NADP+) is thermodynamically wrong (E0' sulfite/H2S ~ -0.12 V vs NADP+/NADPH -0.32 V: dG'0 ~ -115 kJ/mol "
                "for the reduction). Set to the sulfite-reducing direction by DIRECTION_CORRECTIONS, not kept reversible.",
}


DIRECTION_CORRECTIONS = {
    "rxn01022": ("cpd00128", "5'-methylthioadenosine phosphorylase MTAP (EC 2.4.2.28; methionine salvage KEGG M00034, the step "
                             "that recycles the MTA of spermidine synthase): MTA + Pi -> adenine + 5-methylthioribose-1-P. DB '<' "
                             "(MTA synthesis from adenine) is the reverse of the salvage pathway; with it the Pc gapfill disposed of "
                             "MTA by REVERSE SAM hydrolase (MTA + homoserine -> SAM). Integration round 2."),
    "rxn03063": ("cpd00019", "sterol 24-C-methyltransferase ERG6 (EC 2.1.1.41): SAM + zymosterol -> SAH + fecosterol. DB '<' "
                             "(SAH + fecosterol -> SAM) is wrong: SAM-dependent methyl transfer is irreversible (dG'0 well "
                             "below -20 kJ/mol); found by the Pc verifier (anti-DB flux in the ergosterol route). Integration round."),
    # (gene ids cited in the justifications are the Caecom1 ones where the verifier found them; Phchr4_2 carries the same
    # reaction ids: rxn00953_c0, r910_c0, rxn02200_m0, with its own KOfam genes in its GPRs)
    # base id: (compound that must be PRODUCED, justification). The round-2 restore_directions hydrolysis rule
    # ('hydrolysis_rule:general_hydrolase': H2O as a substrate -> hydrolysis direction) also fires on condensations
    # that RELEASE water, run backwards; the DB is '=' for most of them, so the C1 DB layer does not catch them.
    "rxn00953": ("cpd00424", "cystathionine beta-synthase (EC 4.2.1.22, KOfam K01697 gene_10852): L-Ser + L-homocysteine -> "
                             "cystathionine + H2O (a hydro-LYASE, not a hydrolase; the cystathionine-forming step of reverse "
                             "transsulfuration Met -> SAM -> SAH -> Hcy -> cystathionine -> Cys, with CGL r-0339 gene_1417 "
                             "K01758). The hydrolysis rule had set it to cystathionine + H2O -> Ser + Hcy, which removed the "
                             "model's only cysteine synthesis route."),
    "r__DASH__0338": ("s-0888", "custom copy of cystathionine beta-synthase (r-0338, gene_10852, on the custom L-cystathionine "
                                "s-0888 that CGL r-0339 consumes): same justification as rxn00953."),
    "r910": ("cpd00084", "cystathionine beta-synthase / serine sulfhydrase activity (EC 4.2.1.22, gene_10852): L-Ser + H2S -> "
                         "L-Cys + H2O (beta-replacement, water released). Hydrolysis rule had set it to cysteine "
                         "desulfhydration. (Its H2S is the custom m252, a namespace duplicate of cpd00239; left as is.)"),
    "rxn02200": ("cpd00683", "dihydropteroate synthase (EC 2.5.1.15, Fol1 gene_10388, KOfam K00796): 4-aminobenzoate + "
                             "6-hydroxymethyl-7,8-dihydropterin -> 7,8-dihydropteroate + H2O (condensation; DB '='). The "
                             "hydrolysis rule had set dihydropteroate hydrolysis."),
    "rxn34008": ("cpd00239", "sulfite reductase (NADPH), EC 1.8.1.2: sulfite-reducing direction (see DB_DIRECTION_WHITELIST)."),
}




def db_direction(rxn):
    """'>' / '<' / '=' / '' : the ModelSEED DB reversibility of rxn's base id in the MODEL orientation
    (_orientation_vs_db, H2O-tolerant); '' when the base id is not in the DB or the orientation is undetermined."""
    b = rxn.id.rsplit("_", 1)[0]
    db = load_modelseed_reactions()
    rec = db.get(b)
    if not rec:
        return ""
    if rec["rev"] not in (">", "<"):
        return "=" if rec["rev"] == "=" else ""
    o = _orientation_vs_db(rxn, rec["stoich"])
    if o == 0:
        return ""
    return rec["rev"] if o == 1 else _flip(rec["rev"])


def correction_direction(r):
    """+1/-1 = the direction (stored orientation) in which a DIRECTION_CORRECTIONS reaction produces its product, else None."""
    b = r.id.rsplit("_", 1)[0]
    if b not in DIRECTION_CORRECTIONS or r.boundary:
        return None
    prod = DIRECTION_CORRECTIONS[b][0]
    c = sum(co for m, co in r.metabolites.items() if base_id(m) == prod or m.id.rsplit("_", 1)[0] == prod)
    if abs(c) < 1e-12:
        return None
    return 1 if c > 0 else -1


def _note_append(r, key, text):
    old = r.notes.get(key, "")
    r.notes[key] = (old + " | " if old else "") + text


def apply_direction_corrections(model, stage, only_ids=None, db_direction_fn=None, note_key="direction_corrections"):
    rows = []
    dfn = db_direction_fn or db_direction
    for r in sorted(model.reactions, key=lambda x: x.id):
        if only_ids is not None and r.id not in only_ids:
            continue
        s_ = correction_direction(r)
        if s_ is None:
            continue
        before = tuple(r.bounds)
        if before == (0, 0):
            continue
        nb = (0.0, 1000.0) if s_ > 0 else (-1000.0, 0.0)
        if nb != before:
            r.bounds = nb
            _note_append(r, note_key, f"{stage}: direction correction {before}->{nb} (verification)")
        b = r.id.rsplit("_", 1)[0]
        rows.append({"stage": stage, "reaction": r.id, "db_direction_model_orientation": dfn(r),
                     "bounds_before": str(before), "bounds_after": str(r.bounds),
                     "action": "direction_corrected" if nb != before else "already_correct",
                     "justification": DIRECTION_CORRECTIONS[b][1], "gpr": r.gene_reaction_rule[:120],
                     "name": (r.name or "")[:70], "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    return rows


def enforce_db_directions(model, stage, whitelist=None, only_ids=None, db_direction_fn=None, protect=(),
                          note_key="db_direction_enforcement"):
    """Restrict every rxn-id reaction to its ModelSEED-DB direction ('>'/'<', orientation-checked, H2O-tolerant)
    unless its base id is whitelisted (or the reaction id is in `protect`). A reaction that an earlier layer had
    restricted to the DB-forbidden direction only is set to the DB direction (flagged 'conflict_db_overrides').
    The DIRECTION_CORRECTIONS run afterwards. Returns log rows."""
    whitelist = DB_DIRECTION_WHITELIST if whitelist is None else whitelist
    dfn = db_direction_fn or db_direction
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if r.boundary or r.id.startswith("bio") or (only_ids is not None and r.id not in only_ids):
            continue
        base = r.id.rsplit("_", 1)[0]
        if not base.startswith("rxn"):
            continue
        d = dfn(r)
        if d not in (">", "<"):
            continue
        forbidden_open = (r.lower_bound < 0) if d == ">" else (r.upper_bound > 0)
        if not forbidden_open:
            continue
        before = tuple(r.bounds)
        row = {"stage": stage, "reaction": r.id, "db_direction_model_orientation": d, "bounds_before": str(before),
               "gpr": r.gene_reaction_rule[:120], "name": (r.name or "")[:70],
               "equation": r.build_reaction_string(use_metabolite_names=True)[:200]}
        if base in whitelist or r.id in protect:
            row.update(action="whitelisted_kept" if base in whitelist else "protected_kept", bounds_after=str(before),
                       justification=whitelist.get(base, "protected by the caller"))
            rows.append(row)
            continue
        if d == ">":
            nb = (max(r.lower_bound, 0.0), r.upper_bound)
            if nb[1] <= 0:
                nb, act = (0.0, 1000.0), "conflict_db_overrides(earlier layer allowed only the DB-forbidden direction)"
            else:
                act = "restricted_to_db_direction"
        else:
            nb = (r.lower_bound, min(r.upper_bound, 0.0))
            if nb[0] >= 0:
                nb, act = (-1000.0, 0.0), "conflict_db_overrides(earlier layer allowed only the DB-forbidden direction)"
            else:
                act = "restricted_to_db_direction"
        r.bounds = nb
        _note_append(r, note_key, f"{stage}: DB direction '{d}' enforced {before}->{nb}")
        row.update(action=act, bounds_after=str(nb))
        rows.append(row)
    rows += [x for x in apply_direction_corrections(model, stage, only_ids=only_ids, db_direction_fn=dfn)
             if x["action"] == "direction_corrected"]
    return rows


def db_violations(model, whitelist=None, db_direction_fn=None):
    whitelist = DB_DIRECTION_WHITELIST if whitelist is None else whitelist
    dfn = db_direction_fn or db_direction
    out = []
    for r in model.reactions:
        if r.boundary or r.id.startswith("bio") or r.bounds == (0, 0):
            continue
        base = r.id.rsplit("_", 1)[0]
        if not base.startswith("rxn") or base in whitelist:
            continue
        d = dfn(r)
        if (d == ">" and r.lower_bound < 0) or (d == "<" and r.upper_bound > 0):
            out.append(r.id)
    return sorted(out)


def restore_directions(model, cfcmm=None, template=None, use_db=False, metacyc_tokens=True,
                       hydrolysis_rule=True, pump_rule=True, etc_redox_rule=True, protect=(),
                       hydrolysis_guard=True, gene_ec=None, etc_redox_o2_consuming=True):
    """Layered direction restoration for drafts whose KBase 'direction' field is '=' everywhere
    (255060/31/1, 255060/34/1 and their source master_fungal_template_fix 25992/245/2).

    Precedence (first rule that applies wins):
      1. cfcmm: same reaction id in the CFCMM core model 251530/2/2 (orientation-checked) ->
         copy its bounds (curated central carbon / ETC directions).
      1b. etc_redox_rule: reactions linking >= 2 of NAD(P)H / ubiquinol / cyt c2+ / O2 run in
         the electron-donating direction of the strongest donor (no reverse electron transport;
         monooxygenases and oxidases consume O2).
      2. pump_rule: mitochondrial F1Fo-like (ATP/ADP/Pi in m0, H+ c0<->m0) -> ATP-synthesis
         direction; other NTP-hydrolysis-coupled transport (P/V-type H+-ATPases, ABC) ->
         NTP-consuming direction.
      3. hydrolysis_rule: pure phospho-hydrolysis (H2O + X -> Y + Pi/PPi) -> hydrolysis direction; general hydrolase
         pattern (H2O + X -> >= 2 products) -> hydrolysis direction. hydrolysis_guard (default ON, integration round):
         neither rule is applied to a reaction whose EC evidence (DB, model annotation, else KOfam ECs of its genes via
         gene_ec) has no class-3 EC, or (no EC at all) whose template/DB direction is the condensation one
         (_hydrolysis_guard). hydrolysis_guard=False reproduces round 2.
         (etc_redox_o2_consuming, default ON, integration round: an O2-coupled reaction runs O2-consuming, and a
         substrate:cyt c oxidoreductase runs cyt-c-reducing (Cyb2); False reproduces round 2.)
      4. template: Fungi NewModelTemplate 12998/5/7 '>'/'<' (orientation-checked).
      5. metacyc_tokens: custom ids with 'L2R'/'R2L' -> irreversible in stored orientation.
      6. use_db (default OFF): ModelSEED DB reversibility '>'/'<'. OFF because the current DB
         marks GAPDH rxn00781 '<', SDH rxn00288 '<' and FAD-G3PDH rxn00616 '<' (gluconeogenic /
         reverse only), which blocks glycolysis and the TCA cycle in the draft. The DB is used
         instead as evidence inside audit_energy_cycles().
      otherwise left reversible.
    Returns a list of log rows.
    """
    db = load_modelseed_reactions() if (use_db or hydrolysis_guard) else {}
    if (use_db or hydrolysis_guard) and not db:
        raise RuntimeError(f"restore_directions: ModelSEED DB empty at {MSDB_DIR} (set BIOT_MSDB_DIR to the pinned snapshot)")
    log = []
    for r in model.reactions:
        if r.boundary or r.id in protect or r.id.startswith("bio"):
            continue
        before = r.bounds
        rule, new, nb, guard = None, None, None, ""
        b = r.id.rsplit("_", 1)[0]
        kid = r.notes.get("kbase_id", r.id)
        if cfcmm and r.id in cfcmm:
            lb, ub, st = cfcmm[r.id]
            o = _orientation_vs_stoich(r, st)
            if o:
                nb = (lb, ub) if o == 1 else (-ub, -lb)
                new = ">" if nb[0] >= 0 and nb[1] > 0 else "<" if nb[1] <= 0 and nb[0] < 0 else "="
                rule = "cfcmm_251530/2/2" + ("" if o == 1 else "(stored reversed)")
            else:
                rule = "cfcmm:stoichiometry_differs"
        if new is None and etc_redox_rule:
            d = _etc_redox_direction(r, o2_consuming=etc_redox_o2_consuming, cytc_rule=etc_redox_o2_consuming)
            if d:
                new, rule = d, "etc_redox_rule"
        if new is None and pump_rule:
            if _is_mito_atp_synthase(r):
                new = ">" if _coef_by_class(r, "NTP", "m0") > 0 else "<"
                rule = "pump_rule:mito_F1Fo_synthesis_direction"
            else:
                d = _atp_coupled_transport_direction(r)
                if d:
                    new, rule = d, "pump_rule:NTP-hydrolysis-coupled_transport"
        if new is None and pump_rule:
            d = _adenylation_direction(r)
            if d:
                new, rule = d, "pump_rule:adenylation(ATP->AMP+PPi)"
        if new is None and hydrolysis_rule:
            d, hr = _hydrolysis_direction(r), "hydrolysis_rule"
            if not d:
                d, hr = _general_hydrolysis_direction(r), "hydrolysis_rule:general_hydrolase"
            if d:
                ok, guard = _hydrolysis_guard(r, d, db, template, gene_ec) if hydrolysis_guard else (True, "")
                if ok:
                    new, rule = d, hr
                else:
                    guard = f"{hr} '{d}' released by guard: {guard}"
        if new is None and template is not None and b.startswith("rxn"):
            tid = b + "_" + r.id.rsplit("_", 1)[-1][0]
            if tid in template and template[tid][0] in (">", "<"):
                o = _orientation_vs_template(r, template[tid][1])
                if o:
                    new = template[tid][0] if o == 1 else _flip(template[tid][0])
                    rule = "fungi_template_12998/5/7:" + template[tid][0]
        if new is None and metacyc_tokens and ("L2R" in kid or "R2L" in kid):
            new, rule = ">", "metacyc_token:" + ("L2R" if "L2R" in kid else "R2L")
        if new is None and use_db and b.startswith("rxn") and b in db:
            rev = db[b]["rev"]
            if rev in (">", "<"):
                o = _orientation_vs_db(r, db[b]["stoich"])
                if o:
                    new = rev if o == 1 else _flip(rev)
                    rule = f"modelseed_db:{rev}" + ("" if o == 1 else "(model stored reversed)")
        if nb is not None:
            r.bounds = nb
        elif new is not None:
            _set_dir(r, new)
        log.append({"reaction": r.id, "kbase_id": kid, "rule": rule or "none(left reversible)",
                    "direction": new or "=", "bounds_before": str(before), "bounds_after": str(r.bounds),
                    "hydrolysis_guard": guard})
    return log


# --------------------------------------------------------------------------------------
# energy-generating cycle audit
# --------------------------------------------------------------------------------------
def _minimal_atp_route(model, condition, atp_flux=1.0):
    """pFBA flux distribution that delivers `atp_flux` ATP hydrolysis under `condition`
    (label, carbon, aerobic) with minimal total flux. Returns (vmax, fluxes or None)."""
    _, carbon, aerobic = condition
    with model:
        atp_rxn, sign, _ = _setup_atp_problem(model, carbon, aerobic, 1.0, ())
        vmax = model.slim_optimize(error_value=float("nan"))
        if vmax != vmax:
            return vmax, None
        return vmax, None if vmax <= 1e-9 else _pfba_at(model, atp_rxn, sign, min(vmax, atp_flux))


def _pfba_at(model, atp_rxn, sign, value):
    with model:
        if sign > 0:
            atp_rxn.bounds = (value, value)
        else:
            atp_rxn.bounds = (-value, -value)
        model.objective = model.problem.Objective(0)
        sol = cobra.flux_analysis.pfba(model, fraction_of_optimum=1.0)
        return sol.fluxes


def _is_uniport(rxn):
    """Exactly one species (same base id) moving between two compartments, coef +-1."""
    if len(rxn.metabolites) != 2:
        return False
    (m1, c1), (m2, c2) = list(rxn.metabolites.items())
    return base_id(m1) == base_id(m2) and m1.compartment != m2.compartment and c1 == -c2


def _is_unbalanced(rxn):
    """True if a metabolite lacks a usable formula or the reaction is unbalanced in an element
    other than H (H+/charge differences are common protonation-state artifacts)."""
    for m in rxn.metabolites:
        f = m.formula or ""
        if not f or "*" in f or "R" in re.sub(r"(Rb|Ru|Rh|Re|Ra|Rn|Rf|Rg)", "", f):
            return True
    try:
        mb = rxn.check_mass_balance()
    except Exception:
        return True
    return any(k not in ("H", "charge") for k in mb)


def _choose_fix(model, fluxes, protect, whitelist=NTP_FORMING_WHITELIST, tol=1e-7, mode="atp"):
    """Pick one reaction of an ATP-generating route to re-orient. Returns (rxn, forbidden_sign,
    category, justification) or None."""
    db = load_modelseed_reactions()
    cands = []
    for rid, v in fluxes.items():
        if abs(v) < tol:
            continue
        r = model.reactions.get_by_id(rid)
        if r.boundary or rid in protect or _is_atp_hydrolysis(r):
            continue
        b = rid.rsplit("_", 1)[0]
        sgn = 1 if v > 0 else -1
        # net NTP formed by this reaction in the observed direction
        ntp_formed = sgn * _coef_by_class(r, "NTP")
        tags = classify_energy_reaction(r)
        has_custom_met = any(not base_id(m).startswith("cpd") for m in r.metabolites)
        is_rxn = b.startswith("rxn")
        dbrev = db.get(b, {}).get("rev", "") if is_rxn else ""
        gene_less = len(r.genes) == 0
        db_forbids = False
        if is_rxn and dbrev in (">", "<"):
            o = _orientation_vs_db(r, db[b]["stoich"])
            if o:
                allowed = dbrev if o == 1 else _flip(dbrev)
                db_forbids = (allowed == ">" and sgn < 0) or (allowed == "<" and sgn > 0)
        is_nuc_carrier = "nucleotide_carrier" in tags or (
            len(reaction_compartments(r)) > 1 and _coef_by_class(r, "NTP") == 0
            and any(met_class(m) == "NTP" for m in r.metabolites) and _coef_by_class(r, "Pi") == 0)
        is_uniport = _is_uniport(r)
        unbalanced = _is_unbalanced(r)
        if is_rxn and b in whitelist:
            score, cat = 9, "whitelisted"
        elif is_uniport:
            # moving one species between compartments is energy-neutral in FBA (no concentrations);
            # it can be part of a cycle but never its free-energy source
            score, cat = 11, "uniport/diffusion (last resort)"
        elif ntp_formed < 0:
            # forbidding an NTP-consuming direction never removes an energy-generating cycle
            # legitimately (ATP hydrolysis can drive any step); keep as last resort only
            score, cat = 10, "NTP-consuming direction (last resort)"
        elif is_nuc_carrier:
            score, cat = 8, "nucleotide carrier (last resort)"
        elif db_forbids:
            score, cat = -1, f"ModelSEED DB reversibility '{dbrev}' forbids the cycle direction"
        elif ntp_formed > 0 and len(reaction_compartments(r)) == 1:
            score, cat = 0, "NTP-forming kinase/ligase (not whitelisted)"
        elif "H+_translocating" in tags and not _is_mito_atp_synthase(r) \
                and _etc_redox_direction(r) is None:
            hm = sgn * _coef_by_class(r, "H", "m0")
            hc = sgn * _coef_by_class(r, "H", "c0")
            if hm < 0 and hc > 0:
                score, cat = -2, "non-respiratory H+ export from the matrix (m0->c0 uphill; free proton pump in FBA)"
            else:
                score, cat = 7, "H+-translocating transport, downhill/other direction (last resort)"
        elif has_custom_met and unbalanced:
            score, cat = 1, "custom-namespace metabolite, elementally unbalanced or formula unknown"
        elif has_custom_met:
            score, cat = 2, "custom-namespace metabolite bridge"
        elif unbalanced and mode == "redox":
            score, cat = 2, "elementally unbalanced reaction (non-H/charge)"
        elif not is_rxn:
            score, cat = 3, "custom-id reaction without ModelSEED direction"
        elif dbrev in ("?", "=", ""):
            score, cat = 4, f"ModelSEED reversibility '{dbrev or 'n/a'}'"
        else:
            score, cat = 5, f"ModelSEED reversibility '{dbrev}'"
        cands.append((score, 0 if gene_less else 1, abs(v), rid, sgn, cat))
    if not cands:
        return None
    cands.sort(key=lambda x: (x[0], x[1], -x[2], x[3]))
    score, _, _, rid, sgn, cat = cands[0]
    return model.reactions.get_by_id(rid), sgn, cat


def audit_energy_cycles(model, conditions=None, max_iter=300, protect=(), tol=1e-6,
                        whitelist=NTP_FORMING_WHITELIST, log_prefix=""):
    """Iteratively remove ATP-generating cycles that run without carbon.

    For each condition (default: no-carbon aerobic, no-carbon anaerobic): maximise ATP; while
    > tol, take the parsimonious route that delivers 1 ATP, pick one member by priority
    (NTP-forming non-whitelisted kinase > H+-leak transport > custom-namespace bridge >
    custom-id > ModelSEED '?'/'=' > other; gene-less first) and forbid the direction in which
    it carried the cycle flux. Every change is logged. Mutates `model`.
    """
    conditions = conditions or [("no_carbon_aerobic", None, True), ("no_carbon_anaerobic", None, False)]
    log = []
    it = 0
    for cond in conditions:
        while it < max_iter:
            vmax, fl = _minimal_atp_route(model, cond)
            if vmax != vmax:
                log.append({"iter": it, "condition": cond[0], "atp_before": "infeasible", "action": "stop"})
                break
            if vmax <= tol:
                log.append({"iter": it, "condition": cond[0], "atp_before": 0.0, "action": "clean"})
                break
            pick = _choose_fix(model, fl, set(protect), whitelist)
            if pick is None:
                log.append({"iter": it, "condition": cond[0], "atp_before": vmax, "action": "no_candidate"})
                break
            r, sgn, cat = pick
            before = r.bounds
            if sgn > 0:
                r.upper_bound = 0
            else:
                r.lower_bound = 0
            route = [f"{k}:{round(float(v), 3)}" for k, v in fl.items()
                     if abs(v) > 1e-7 and not model.reactions.get_by_id(k).boundary]
            log.append({"iter": it, "condition": cond[0], "atp_before": round(float(vmax), 4),
                        "reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id),
                        "action": "forbid_forward" if sgn > 0 else "forbid_reverse",
                        "category": cat, "bounds_before": str(before), "bounds_after": str(r.bounds),
                        "equation": r.build_reaction_string()[:200],
                        "route_size": len(route), "route": " ".join(route)[:1500]})
            it += 1
    return log


REDOX_TEST_CARRIERS = [
    # (oxidized, reduced, extra_H_on_reduced_side)
    ("cpd00003_c0", "cpd00004_c0", True),    # NAD+/NADH cytosol
    ("cpd00006_c0", "cpd00005_c0", True),    # NADP+/NADPH cytosol
    ("cpd00003_m0", "cpd00004_m0", True),    # NAD+/NADH matrix
    ("cpd15290_m0", "cpd15291_m0", False),   # ubiquinone-6 / ubiquinol-6 matrix
]


def audit_redox_sinks(model, carriers=None, max_iter=200, protect=(), tol=1e-6):
    """Find and break electron sinks: with NO carbon, NO O2 and CO2 uptake closed, a free
    reductant source (e.g. NAD+ + H+ -> NADH) must not carry flux; if it does, the network can
    discard electrons without an acceptor (elementally unbalanced reactions, namespace-duplicate
    redox carriers), which inflates anaerobic/aerobic ATP yields. Same fix logic as
    audit_energy_cycles (mode='redox'). Mutates model; returns log rows."""
    carriers = carriers or REDOX_TEST_CARRIERS
    log = []
    it = 0
    for ox, red, h in carriers:
        if ox not in model.metabolites or red not in model.metabolites:
            continue
        cmp_ = red.rsplit("_", 1)[-1]
        while it < max_iter:
            with model:
                relax_maintenance(model)
                for r in model.reactions:
                    if r.id.startswith("bio"):
                        r.bounds = (0, 0)
                media = atp_test_media(None, False)
                media["cpd00011"] = (0, 1000)
                apply_media(model, media)
                src = Reaction("TEST_reductant_source")
                st = {model.metabolites.get_by_id(ox): -1, model.metabolites.get_by_id(red): 1}
                hid = f"cpd00067_{cmp_}"
                if h and hid in model.metabolites:
                    st[model.metabolites.get_by_id(hid)] = -1
                src.add_metabolites(st)
                src.bounds = (0, 1000)
                model.add_reactions([src])
                model.objective = src
                vmax = model.slim_optimize(error_value=float("nan"))
                fl = None
                if vmax == vmax and vmax > tol:
                    src.bounds = (min(vmax, 1.0), min(vmax, 1.0))
                    model.objective = model.problem.Objective(0)
                    fl = cobra.flux_analysis.pfba(model, fraction_of_optimum=1.0).fluxes.drop("TEST_reductant_source")
            if vmax != vmax or vmax <= tol:
                log.append({"iter": it, "condition": f"redox_sink:{red}", "atp_before": 0.0 if vmax == vmax else "infeasible",
                            "action": "clean"})
                break
            pick = _choose_fix(model, fl, set(protect), mode="redox")
            if pick is None:
                log.append({"iter": it, "condition": f"redox_sink:{red}", "atp_before": vmax, "action": "no_candidate"})
                break
            r, sgn, cat = pick
            before = r.bounds
            if sgn > 0:
                r.upper_bound = 0
            else:
                r.lower_bound = 0
            route = [f"{k}:{round(float(v), 3)}" for k, v in fl.items() if abs(v) > 1e-7
                     and not model.reactions.get_by_id(k).boundary]
            log.append({"iter": it, "condition": f"redox_sink:{red}", "atp_before": round(float(vmax), 4),
                        "reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id),
                        "action": "forbid_forward" if sgn > 0 else "forbid_reverse", "category": cat,
                        "bounds_before": str(before), "bounds_after": str(r.bounds),
                        "equation": r.build_reaction_string()[:200], "route_size": len(route),
                        "route": " ".join(route)[:1500]})
            it += 1
    return log


SHUTTLE_H_ALLOWANCE = 3   # H+ (m0->c0) granted per transfer: a shuttle costing < 4 H+ beats NDE
SHUTTLE_TESTS = [
    # a cheap c0 -> m0 transfer of reducing equivalents is detected by adding the REVERSE transfer
    # (plus SHUTTLE_H_ALLOWANCE H+ moved m0 -> c0) as an irreversible test reaction; it can only
    # carry flux if the network closes the loop at a cost of <= SHUTTLE_H_ALLOWANCE H+.
    ("NADH_c->NADH_m", {"cpd00004_m0": -1, "cpd00003_c0": -1, "cpd00003_m0": 1, "cpd00004_c0": 1}, True),
    ("NADPH_c->NADH_m", {"cpd00004_m0": -1, "cpd00006_c0": -1, "cpd00003_m0": 1, "cpd00005_c0": 1}, True),
    ("NADH_c->NADPH_m", {"cpd00005_m0": -1, "cpd00003_c0": -1, "cpd00006_m0": 1, "cpd00004_c0": 1}, True),
    # matrix -> cytosol transfers that drag >= 1 H+ out of the matrix (redox-carrier proton pump,
    # e.g. a compartment-duplicated NADPH-dependent reductase pair + uniports): test = reverse
    # transfer that moves 1 H+ c0 -> m0; no H+ allowance.
    ("NADPH_m->NADPH_c+H+out", {"cpd00005_c0": -1, "cpd00006_m0": -1, "cpd00006_c0": 1, "cpd00005_m0": 1,
                                "cpd00067_c0": -1, "cpd00067_m0": 1}, False),
    ("NADH_m->NADH_c+H+out", {"cpd00004_c0": -1, "cpd00003_m0": -1, "cpd00003_c0": 1, "cpd00004_m0": 1,
                              "cpd00067_c0": -1, "cpd00067_m0": 1}, False),
    ("NADH_m->NADPH_c+H+out", {"cpd00005_c0": -1, "cpd00003_m0": -1, "cpd00006_c0": 1, "cpd00004_m0": 1,
                               "cpd00067_c0": -1, "cpd00067_m0": 1}, False),
]


def audit_redox_shuttles(model, tests=None, max_iter=100, protect=(), tol=1e-6,
                         h_allowance=SHUTTLE_H_ALLOWANCE):
    """CFCMM convention: cytosolic NADH reaches the ETC only through NDE (rxn09524_m0, no
    pumping); there is no cost-free cytosol->matrix NAD(P)H shuttle (else glucose gives >30).
    For each test, the reverse transfer (e.g. NADH_m + NAD_c -> NAD_m + NADH_c) is added as an
    irreversible test reaction under no-carbon anaerobic conditions; flux through it means the
    network can perform the forward transfer for free (a loop). Breaks it with the
    audit_energy_cycles fix logic (mode='redox'). Mutates model; returns log rows."""
    tests = tests or SHUTTLE_TESTS
    log = []
    it = 0
    for label, st, allow in tests:
        if any(k not in model.metabolites for k in st):
            continue
        while it < max_iter:
            with model:
                relax_maintenance(model)
                for r in model.reactions:
                    if r.id.startswith("bio"):
                        r.bounds = (0, 0)
                apply_media(model, atp_test_media(None, False))
                t = Reaction("TEST_shuttle")
                st2 = dict(st)
                if allow and h_allowance and "cpd00067_m0" in model.metabolites and "cpd00067_c0" in model.metabolites:
                    st2["cpd00067_m0"] = st2.get("cpd00067_m0", 0) - h_allowance
                    st2["cpd00067_c0"] = st2.get("cpd00067_c0", 0) + h_allowance
                t.add_metabolites({model.metabolites.get_by_id(k): v for k, v in st2.items()})
                t.bounds = (0, 1000)
                model.add_reactions([t])
                model.objective = t
                vmax = model.slim_optimize(error_value=float("nan"))
                fl = None
                if vmax == vmax and vmax > tol:
                    t.bounds = (min(vmax, 1.0), min(vmax, 1.0))
                    model.objective = model.problem.Objective(0)
                    fl = cobra.flux_analysis.pfba(model, fraction_of_optimum=1.0).fluxes.drop("TEST_shuttle")
            if vmax != vmax or vmax <= tol:
                log.append({"iter": it, "condition": f"shuttle:{label}", "atp_before": 0.0 if vmax == vmax else "infeasible",
                            "action": "clean"})
                break
            pick = _choose_fix(model, fl, set(protect), mode="redox")
            if pick is None:
                log.append({"iter": it, "condition": f"shuttle:{label}", "atp_before": vmax, "action": "no_candidate"})
                break
            r, sgn, cat = pick
            before = r.bounds
            if sgn > 0:
                r.upper_bound = 0
            else:
                r.lower_bound = 0
            route = [f"{k}:{round(float(v), 3)}" for k, v in fl.items() if abs(v) > 1e-7
                     and not model.reactions.get_by_id(k).boundary]
            log.append({"iter": it, "condition": f"shuttle:{label}", "atp_before": round(float(vmax), 4),
                        "reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id),
                        "action": "forbid_forward" if sgn > 0 else "forbid_reverse", "category": cat,
                        "bounds_before": str(before), "bounds_after": str(r.bounds),
                        "equation": r.build_reaction_string()[:200], "route_size": len(route),
                        "route": " ".join(route)[:1500]})
            it += 1
    return log


# --------------------------------------------------------------------------------------
# CFCMM ETC graft
# --------------------------------------------------------------------------------------
def _copy_metabolite(src_met, target_model):
    if src_met.id in target_model.metabolites:
        return target_model.metabolites.get_by_id(src_met.id), False
    m = Metabolite(src_met.id, formula=src_met.formula, name=src_met.name,
                   compartment=src_met.compartment, charge=src_met.charge)
    m.notes["added_by"] = "graft_cfcmm_etc"
    target_model.add_metabolites([m])
    return m, True


def _net_transport_signature(rxn):
    """frozenset of (base_id, compartment, coef) excluding nothing: used to detect equivalent
    c0<->m0 transporters (same net stoichiometry, either orientation)."""
    st = {(base_id(m), m.compartment): c for m, c in rxn.metabolites.items()}
    return frozenset(st.items()), frozenset({k: -v for k, v in st.items()}.items())


def _find_equivalent(model, src_rxn):
    fwd, rev = _net_transport_signature(src_rxn)
    hits = []
    for r in model.reactions:
        if r.boundary:
            continue
        sig = frozenset({(base_id(m), m.compartment): c for m, c in r.metabolites.items()}.items())
        if sig == fwd or sig == rev:
            hits.append(r)
    return hits


def graft_cfcmm_etc(model, cfcmm_model, gene_map=None, add_aox=False, aox_source=None,
                    quinone_strategy="merge_qh2_into_q6h2", quarantine=True, add_support_transport=True,
                    graft_ids=None):
    """Graft the curated CFCMM mitochondrial ETC into `model` (mutates it) and quarantine the
    native ETC. Returns a dict with change logs.

    gene_map: {rxn_id: GPR string in target gene ids} (Track B output). Missing -> GPR '' and
              notes['gpr_status'] = 'pending_trackB_gpr'.
    quinone_strategy:
      'merge_qh2_into_q6h2' (default): the drafts' m0 quinone pool mixes ubiquinone-6
          (cpd15290/cpd15291) with the generic ModelSEED 'Q'/'QH2' (cpd11669/cpd11665); rename
          cpd11665_m0 -> cpd15291_m0 and cpd11669_m0 -> cpd15290_m0 in every m0 reaction so a
          single Q6/Q6H2 pool (the CFCMM one) remains. No Q8 is used in m0 by the drafts.
      'rename_q6_to_q8': rename cpd15290/15291 -> cpd15560/15561 in grafted reactions (only
          sensible if the target m0 pool is Q8).
      'none'
    quarantine: block native ETC (F1Fo duplicates, terminal oxidases, CIII-like, NAD(P)H:Q,
      H+-translocating redox, bacterial cytosolic chain, non-grafted ADP/ATP carriers) and
      constrain non-mitochondrial H+-ATPases to hydrolysis.
    add_aox: add frxn16346_m0 (O2 + 2 Q6H2 -> 2 H2O + 2 Q6) IRREVERSIBLE (stored '=' in
      251530/107/1; made '>' here).
    """
    gene_map = gene_map or {}
    graft_ids = list(graft_ids or CFCMM_ETC_GRAFT)
    log = {"added": [], "replaced": [], "quinone": [], "quarantined": [], "constrained": [],
           "support_transport": [], "new_metabolites": [], "missing_in_cfcmm": []}

    # 1. quinone harmonisation (native reactions, before adding grafted ones)
    if quinone_strategy == "merge_qh2_into_q6h2":
        for generic, q6 in (("cpd11665_m0", "cpd15291_m0"), ("cpd11669_m0", "cpd15290_m0")):
            if generic not in model.metabolites:
                continue
            old = model.metabolites.get_by_id(generic)
            new, created = _copy_metabolite(cfcmm_model.metabolites.get_by_id(q6), model)
            if created:
                log["new_metabolites"].append(new.id)
            for r in sorted(old.reactions, key=lambda x: x.id):   # round 2: sorted (set order is not stable)
                c = r.metabolites[old]
                r.add_metabolites({old: -c, new: c})
                log["quinone"].append({"reaction": r.id, "change": f"{generic} -> {q6} (coef {c})",
                                       "equation_after": r.build_reaction_string()[:200]})
    rename = {}
    if quinone_strategy == "rename_q6_to_q8":
        rename = {"cpd15290_m0": "cpd15560_m0", "cpd15291_m0": "cpd15561_m0"}

    # 2. add grafted reactions
    def _add_from_cfcmm(rid, note):
        if rid not in cfcmm_model.reactions:
            log["missing_in_cfcmm"].append(rid)
            return None
        src = cfcmm_model.reactions.get_by_id(rid)
        stoich = {}
        for m, c in src.metabolites.items():
            tid = rename.get(m.id, m.id)
            if tid != m.id:
                if tid not in model.metabolites:
                    raise KeyError(f"{tid} not in target model for rename strategy")
                tm = model.metabolites.get_by_id(tid)
            else:
                tm, created = _copy_metabolite(m, model)
                if created:
                    log["new_metabolites"].append(tm.id)
            stoich[tm] = stoich.get(tm, 0) + c
        native_gpr = ""
        if rid in model.reactions:
            old = model.reactions.get_by_id(rid)
            native_gpr = old.gene_reaction_rule
            log["replaced"].append({"reaction": rid, "old_equation": old.build_reaction_string()[:200],
                                    "native_gpr": native_gpr})
            model.remove_reactions([old])
        r = Reaction(rid, name=src.name or note, lower_bound=src.lower_bound, upper_bound=src.upper_bound)
        r.add_metabolites(stoich)
        model.add_reactions([r])
        gpr = gene_map.get(rid, "")
        if gpr:
            r.gene_reaction_rule = gpr
            r.notes["gpr_status"] = "trackB"
        elif native_gpr:
            # [review fix] keep the draft's own genome-derived GPR when an existing reaction with the
            # same id is replaced and Track B provides none (previously rxn09417_m0 lost gene_7347)
            r.gene_reaction_rule = native_gpr
            r.notes["gpr_status"] = "native_draft_gpr_kept(trackB_pending)"
        else:
            r.notes["gpr_status"] = "pending_trackB_gpr"
        r.notes["source"] = "CFCMM 251530/2/2 (CoreFungalModelTemplate_V5)"
        r.notes["graft_role"] = note
        log["added"].append({"reaction": rid, "role": note, "bounds": str(r.bounds),
                             "gpr_status": r.notes["gpr_status"], "equation": r.build_reaction_string()})
        return r

    for rid in graft_ids:
        _add_from_cfcmm(rid, CFCMM_ETC_GRAFT.get(rid, "grafted"))

    if add_support_transport:
        for rid, note in CFCMM_SUPPORT_TRANSPORT.items():
            if rid not in cfcmm_model.reactions:
                log["missing_in_cfcmm"].append(rid)
                continue
            eq = [r for r in _find_equivalent(model, cfcmm_model.reactions.get_by_id(rid)) if r.id != rid]
            usable = [r for r in eq if r.lower_bound < 0 and r.upper_bound > 0]
            if usable:
                log["support_transport"].append({"reaction": rid, "action": "not_added",
                                                 "equivalent": ";".join(r.id for r in usable)})
            else:
                r = _add_from_cfcmm(rid, note)
                log["support_transport"].append({"reaction": rid, "action": "added",
                                                 "equivalent": ";".join(x.id for x in eq)})

    if add_aox:
        if aox_source is not None and AOX_ID in aox_source.reactions:
            src = aox_source.reactions.get_by_id(AOX_ID)
            st = {model.metabolites.get_by_id(m.id) if m.id in model.metabolites else _copy_metabolite(m, model)[0]: c
                  for m, c in src.metabolites.items()}
        else:
            st = {model.metabolites.get_by_id(k): v for k, v in
                  {"cpd00007_m0": -1, "cpd15291_m0": -2, "cpd00001_m0": 2, "cpd15290_m0": 2}.items()}
        aox = Reaction(AOX_ID, name="Alternative oxidase (ubiquinol-6), irreversible", lower_bound=0, upper_bound=1000)
        aox.add_metabolites(st)
        aox.notes.update({"gpr_status": "pending_trackB_gpr",
                          "source": "251530/107/1 frxn16346_m0 (stored '='; made irreversible)"})
        if AOX_ID in model.reactions:
            model.remove_reactions([model.reactions.get_by_id(AOX_ID)])
        model.add_reactions([aox])
        log["added"].append({"reaction": AOX_ID, "role": "alternative oxidase", "bounds": str(aox.bounds),
                             "gpr_status": "pending_trackB_gpr", "equation": aox.build_reaction_string()})

    # 3. quarantine native ETC
    if quarantine:
        grafted = set(graft_ids) | {x["reaction"] for x in log["added"]}
        for r in model.reactions:
            if r.boundary or r.id in grafted:
                continue
            tags = set(classify_energy_reaction(r))
            b = r.id.rsplit("_", 1)[0]
            reason = None
            redox_q = any(met_class(m) in ("Q", "cytc") and (base_id(m) in ETC_QUINONES or met_class(m) == "cytc")
                          for m in r.metabolites)
            if b in BACTERIAL_ETC_BASE:
                reason = "bacterial cytosolic ETC (synthesis.md step 3)"
            elif "H+-ATPase/ATP_synthase" in tags and _is_mito_atp_synthase(r):
                reason = "native mitochondrial F1Fo duplicate (different H+/ATP)"
            elif "terminal_oxidase" in tags:
                reason = "native terminal oxidase (cyt c / quinol + O2)"
            elif "Q:cytc_reductase(CIII-like)" in tags:
                reason = "native complex-III-like quinol:cyt c reductase"
            elif any(redox_form(m) == ("NAD", "red") for m in r.metabolites) and any(
                    met_class(m) == "cytc" for m in r.metabolites):
                reason = "native NAD(P)H:cytochrome c reductase (bypasses Complex III; absent from CFCMM)"
            elif "NAD(P)H:Q_oxidoreductase" in tags and redox_q:
                reason = "native NAD(P)H:quinone oxidoreductase (CI/NDH-2 duplicate)"
            elif "H+_translocating" in tags and redox_q:
                reason = "H+-translocating quinone/cyt c redox reaction"
            elif "H+_translocating" in tags and any(met_class(m) == "NAD(P)H" for m in r.metabolites) \
                    and ("e0" in proton_translocation(r)):
                reason = "cytosol->extracellular H+-pumping NAD(P)H oxidation"
            elif "nucleotide_carrier" in tags and {"c0", "m0"} <= reaction_compartments(r) \
                    and any(base_id(m) == ATP and m.compartment == "m0" for m in r.metabolites) \
                    and any(base_id(m) == ATP and m.compartment == "c0" for m in r.metabolites):
                reason = "native c0<->m0 ATP/ADP carrier (CFCMM rxn09780_c0 is the H+-coupled one kept)"
            if reason:
                log["quarantined"].append({"reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id),
                                           "reason": reason, "bounds_before": str(r.bounds),
                                           "equation": r.build_reaction_string()[:220]})
                r.bounds = (0, 0)
                r.notes["quarantined_by"] = "graft_cfcmm_etc: " + reason
                continue
            if "H+-ATPase/ATP_synthase" in tags or "ATPase-coupled_transport" in tags:
                d = _atp_coupled_transport_direction(r)
                if d:
                    before = r.bounds
                    if d == ">":
                        r.lower_bound = 0
                    else:
                        r.upper_bound = 0
                    if r.bounds != before:
                        log["constrained"].append({"reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id),
                                                   "reason": "non-mitochondrial NTP-hydrolysing pump: hydrolysis only",
                                                   "bounds_before": str(before), "bounds_after": str(r.bounds),
                                                   "equation": r.build_reaction_string()[:220]})
    return log


def check_grafted_flux(model, rxn_ids, condition=("glucose_aerobic", GLUCOSE, True), fraction=0.0):
    """FVA (at `fraction` of max ATP) for grafted reactions under an ATP-test condition."""
    from cobra.flux_analysis import flux_variability_analysis
    _, carbon, aerobic = condition
    with model:
        _setup_atp_problem(model, carbon, aerobic, 1.0, ())
        ids = [r for r in rxn_ids if r in model.reactions]
        fva = flux_variability_analysis(model, reaction_list=ids, fraction_of_optimum=fraction)
    return {rid: (round(float(fva.loc[rid, "minimum"]), 4), round(float(fva.loc[rid, "maximum"]), 4)) for rid in fva.index}


def suspect_category(rxn, sgn=None):
    """Evidence-backed reason to distrust a reaction (or its direction sgn) in an ATP test, or
    None. Used to restrict greedy_overyield_fix to justifiable changes."""
    b = rxn.id.rsplit("_", 1)[0]
    db = load_modelseed_reactions()
    if b.startswith("rxn") and b in db and db[b]["rev"] in (">", "<") and sgn is not None:
        o = _orientation_vs_db(rxn, db[b]["stoich"])
        if o:
            allowed = db[b]["rev"] if o == 1 else _flip(db[b]["rev"])
            if (allowed == ">" and sgn < 0) or (allowed == "<" and sgn > 0):
                return f"ModelSEED DB reversibility '{db[b]['rev']}' forbids the used direction"
    if any(base_id(m) in ("cpd11620", "cpd11621") for m in rxn.metabolites):
        return "ferredoxin-dependent (anaerobe-type, e.g. PFOR/Fd:NADP) route in an aerobic fungus"
    if any(not base_id(m).startswith("cpd") for m in rxn.metabolites):
        return "uses a custom-namespace metabolite (duplicate pool of a ModelSEED compound)"
    if _is_unbalanced(rxn):
        return "elementally unbalanced (non-H) or formula unknown"
    if sgn is not None and "H+_translocating" in classify_energy_reaction(rxn) and _etc_redox_direction(rxn) is None:
        if sgn * _coef_by_class(rxn, "H", "m0") < 0 and sgn * _coef_by_class(rxn, "H", "c0") > 0:
            return "non-respiratory H+ export from the matrix (uphill)"
    if sgn is not None and len(reaction_compartments(rxn)) == 1 and sgn * _coef_by_class(rxn, "NTP") > 0 \
            and b not in NTP_FORMING_WHITELIST:
        return "NTP formed by a non-whitelisted kinase/ligase"
    return None


def greedy_overyield_fix(model, condition, target, protect=(), max_steps=15, tol=1e-6, kos=(),
                         extra=None, suspect_only=True):
    """If max ATP under `condition` exceeds `target`, scan the flux-carrying, non-protected,
    non-boundary reactions of the parsimonious optimum; for each, forbid the direction it carries
    flux in and re-solve; apply (greedily) the single change that lowers the yield the most while
    keeping it >= target - tol; repeat. Not guaranteed minimal (greedy). Returns log rows.
    kos/extra: knockouts / extra reactions defining the test variant (e.g. AOX + CIII KO)."""
    label, carbon, aerobic = condition
    log = []

    def _y(**kw):
        with model:
            if extra:
                model.add_reactions([r.copy() for r in extra if r.id not in model.reactions])
            return atp_yield(model, carbon, aerobic, kos=kos, **kw)

    for _ in range(max_steps):
        r0 = _y()
        y0 = r0.get("yield_")
        if y0 is None or y0 != y0 or y0 <= target + tol:
            log.append({"condition": label, "variant_kos": ";".join(kos), "yield_before": y0,
                        "action": "target_met" if y0 == y0 else "no_solution"})
            break
        fl = r0["_fluxes"]
        best = None
        n = 0
        for rid, v in fl.items():
            if abs(v) < 1e-7 or rid in protect or rid not in model.reactions:
                continue
            r = model.reactions.get_by_id(rid)
            if r.boundary or _is_atp_hydrolysis(r) or _is_uniport(r):
                continue
            why = suspect_category(r, 1 if v > 0 else -1)
            if suspect_only and why is None:
                continue
            n += 1
            old = r.bounds
            if v > 0:
                r.upper_bound = 0
            else:
                r.lower_bound = 0
            y = _y(pfba=False).get("yield_")
            r.bounds = old
            if y is None or y != y:
                continue
            if y >= target - tol and y < y0 - tol and (best is None or y < best[2]):
                best = (r, 1 if v > 0 else -1, y, why)
        if best is None:
            log.append({"condition": label, "variant_kos": ";".join(kos), "yield_before": y0,
                        "action": "no_single_change_lowers_yield_within_target", "n_candidates": n})
            break
        r, sgn, y, why = best
        before = r.bounds
        if sgn > 0:
            r.upper_bound = 0
        else:
            r.lower_bound = 0
        # [review fix] notes are plain dicts and are NOT reverted by `with model:`; register the
        # change with the model context so a test-only constraint does not leave a stale note
        # (previously rxn00506_m0 in the non-Hfix JSON carried 'constrained_by' with open bounds)
        from cobra.util.context import get_context
        _old_note = r.notes.get("constrained_by")
        r.notes["constrained_by"] = f"greedy_overyield_fix:{label}"
        _ctx = get_context(r)
        if _ctx is not None:
            def _restore(rxn=r, val=_old_note):
                if val is None:
                    rxn.notes.pop("constrained_by", None)
                else:
                    rxn.notes["constrained_by"] = val
            _ctx(_restore)
        log.append({"condition": label, "variant_kos": ";".join(kos), "yield_before": y0, "yield_after": y,
                    "reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id),
                    "action": "forbid_forward" if sgn > 0 else "forbid_reverse",
                    "bounds_before": str(before), "bounds_after": str(r.bounds),
                    "justification": why or "unrestricted greedy pick (no suspect category)",
                    "tags": ";".join(classify_energy_reaction(r)), "gpr": r.gene_reaction_rule[:80],
                    "equation": r.build_reaction_string()[:220],
                    "names": " + ".join(sorted({m.name[:25] for m in r.metabolites}))[:220],
                    "n_candidates": n})
    return log


_DB_FORMULA = {}


def db_formula(cpd):
    """Formula of a ModelSEED compound from the local ModelSEEDDatabase (current protonation)."""
    if not _DB_FORMULA:
        csv.field_size_limit(10 ** 9)
        for f in sorted([f for f in glob.glob(os.path.join(MSDB_DIR, "compound_*.tsv")) if re.search(r"compound_\d+\.tsv$", f)]):
            with open(f) as fh:
                rd = csv.reader(fh, delimiter="\t")
                hdr = next(rd)
                i = hdr.index("formula")
                for row in rd:
                    if len(row) > i:
                        _DB_FORMULA[row[0]] = row[i]
    return _DB_FORMULA.get(cpd)


def h_balance_db(rxn):
    """H balance (products - reactants) using ModelSEED DB formulas; None if any formula is
    unknown/non-ModelSEED."""
    tot = 0.0
    for m, c in rxn.metabolites.items():
        f = db_formula(base_id(m))
        if not f or "R" in re.sub(r"(Rb|Ru|Rh|Re|Ra|Rn|Rf|Rg)", "", f) or "*" in f:
            return None
        mm = re.findall(r"H(\d*)(?![a-z])", f)
        n = sum(int(x) if x else 1 for x in mm)
        tot += c * n
    return tot


def matrix_h_imbalances(model, condition=("glucose_aerobic", GLUCOSE, True), kos=(), extra=None):
    """Flux-carrying reactions (parsimonious ATP optimum) that are H-unbalanced with the model's
    OWN formulas and exchange H+ with m0: each one silently creates/destroys matrix protons and
    therefore shifts the ATP yield. Returns rows (reaction, H imbalance, flux, H created)."""
    _, carbon, aerobic = condition
    with model:
        if extra:
            model.add_reactions([r.copy() for r in extra if r.id not in model.reactions])
        res = atp_yield(model, carbon, aerobic, kos=kos)
        fl = res["_fluxes"]
        rows = []
        for rid, v in fl.items():
            if abs(v) < 1e-6:
                continue
            r = model.reactions.get_by_id(rid)
            if r.boundary or any((not x.formula) or "*" in str(x.formula) for x in r.metabolites):
                continue
            if "m0" not in reaction_compartments(r):
                continue
            h = r.check_mass_balance().get("H", 0)
            hdb = h_balance_db(r)
            if abs(h) > 1e-9 or (hdb is not None and abs(hdb) > 1e-9):
                rows.append({"reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id),
                             "H_imbalance_model_formulas": h, "H_imbalance_DB_formulas": hdb,
                             "flux": round(float(v), 4), "equation": r.build_reaction_string()[:200]})
    return rows


def rebalance_h(model, rxn_ids, compartment="m0", use_db=False):
    """Adjust the H+ (compartment) coefficient of each reaction so it is H-balanced, with the
    model's own formulas (default) or ModelSEED DB formulas (use_db=True; NOT recommended for KBase
    FBAModel objects, whose compound formulas follow an older protonation convention). Returns change rows. Use
    inside `with model:` for a test-only change."""
    out = []
    for rid in rxn_ids:
        r = model.reactions.get_by_id(rid)
        h = h_balance_db(r) if use_db else r.check_mass_balance().get("H", 0)
        if h is None:
            continue
        hp = model.metabolites.get_by_id(f"{HPLUS}_{compartment}")
        if abs(h) > 1e-9:
            r.add_metabolites({hp: -h})
            out.append({"reaction": rid, "H_added_to_coef": -h, "equation_after": r.build_reaction_string()[:200]})
    return out


# --------------------------------------------------------------------------------------
# misc
# --------------------------------------------------------------------------------------
def write_tsv(rows, path, columns=None):
    import pandas as pd
    df = pd.DataFrame(rows)
    if columns:
        df = df[[c for c in columns if c in df.columns]]
    df.to_csv(path, sep="\t", index=False)
    return df


def model_from_mstemplate(path):
    """Full-template cobra model from a ModelSEEDpy MSTemplate JSON (e.g. CFCMM_from_S11)."""
    from modelseedpy.core.mstemplate import MSTemplateBuilder
    from modelseedpy.core.msbuilder import MSBuilder
    with open(path) as fh:
        tpl = MSTemplateBuilder.from_dict(json.load(fh)).build()
    return MSBuilder.build_full_template_model(tpl, model_id="CFCMM_from_S11")


# ======================================================================================
# Round 2 (pc_chain): direction QC, evidence for direction constraints, global H bookkeeping,
# acceptance audits (ATP from nothing in every compartment, redox creation, per-exchange
# ATP-per-carbon scan with an electron-based ceiling, joint co-feeding screens).
# None of these functions uses a benchmark value as a target.
# ======================================================================================
_DIR_CLASS = {"=": "reversible", "<=>": "reversible", ">": "forward", "=>": "forward", "->": "forward",
              "<": "reverse", "<=": "reverse", "<-": "reverse"}


def direction_report(fbamodel_obj, flag_frac=0.9):
    """Count the STORED direction field of a KBase FBAModel ('=', '>', '<'; '<=>' etc. normalised).

    fbamodel_obj: a 'ws/obj/ver' ref (read through the cache, read-only), a fetch_kbase_object() result
    ({'info','data'}), the FBAModel data dict itself, or a cobra.Model loaded by load_kbase_model (uses
    notes['kbase_direction']). Returns a dict; flag = 'ALL_REVERSIBLE' when no reaction is stored
    irreversible (the default_temp drafts 255060/31/1 and 34/1 are 100 % '='/'<=>' because their source
    master_fungal_template_fix 25992/245/2 is), 'MOSTLY_REVERSIBLE' when the reversible share is
    >= flag_frac, else 'ok'. Step-2 QC on new Track A drafts should stop on either flag: every
    ATP/FBA number of such a model is unbounded until restore_directions + audits are run."""
    ref = None
    dirs = []
    if isinstance(fbamodel_obj, str):
        ref = fbamodel_obj
        fbamodel_obj = fetch_kbase_object(fbamodel_obj)
    if isinstance(fbamodel_obj, cobra.Model):
        ref = fbamodel_obj.notes.get("kbase_ref", fbamodel_obj.id)
        dirs = [r.notes.get("kbase_direction") for r in fbamodel_obj.reactions
                if not r.boundary and r.notes.get("kbase_direction") is not None]
    else:
        data = fbamodel_obj.get("data", fbamodel_obj)
        if "info" in fbamodel_obj and ref is None:
            i = fbamodel_obj["info"]
            ref = f"{i[6]}/{i[0]}/{i[4]}"
        dirs = [r.get("direction", "") for r in data.get("modelreactions", [])]
    raw = {}
    cls = {"reversible": 0, "forward": 0, "reverse": 0, "unknown": 0}
    for d in dirs:
        raw[d] = raw.get(d, 0) + 1
        cls[_DIR_CLASS.get(d, "unknown")] += 1
    n = len(dirs)
    n_irr = cls["forward"] + cls["reverse"]
    frac = cls["reversible"] / n if n else float("nan")
    flag = "no_reactions" if n == 0 else ("ALL_REVERSIBLE" if n_irr == 0 else
                                          ("MOSTLY_REVERSIBLE" if frac >= flag_frac else "ok"))
    return {"ref": ref, "n_reactions": n, "stored_direction_counts": dict(sorted(raw.items())),
            "n_reversible('='/'<=>')": cls["reversible"], "n_forward('>')": cls["forward"],
            "n_reverse('<')": cls["reverse"], "n_unknown": cls["unknown"],
            "frac_reversible": round(frac, 4) if n else None, "flag": flag}


def _formula_ok(f):
    return bool(f) and "*" not in f and "R" not in re.sub(r"(Rb|Ru|Rh|Re|Ra|Rn|Rf|Rg)", "", f)


def rebalance_h_compartment(model, compartment="m0", skip_ids=()):
    """Mechanistic H+ bookkeeping, NOT route-selected: every non-boundary reaction whose species are ALL in
    `compartment`, all have usable formulas, and that is unbalanced ONLY in H under the model's OWN formulas
    (charges ignored: the KBase objects store charge 1 for most compounds) gets its `compartment` H+
    coefficient adjusted so H balances. Multi-compartment reactions are NOT touched (which side the H+
    belongs to is ambiguous; they are listed with action 'listed_only'). Model formulas, not DB formulas,
    are used because the KBase objects follow one older, internally consistent protonation convention
    (mixing in DB formulas breaks NAD(H)/FADH2 bookkeeping; see README). Returns rows (also for the
    listed-only reactions) with the DB-formula H balance for comparison."""
    hp_id = f"{HPLUS}_{compartment}"
    if hp_id not in model.metabolites:
        return []
    hp = model.metabolites.get_by_id(hp_id)
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if r.boundary or r.id in skip_ids or r.id.startswith("bio"):
            continue
        cmps = reaction_compartments(r)
        if compartment not in cmps:
            continue
        if not all(_formula_ok(m.formula) for m in r.metabolites):
            continue
        mb = r.check_mass_balance()
        if not mb or set(mb) - {"H", "charge"} or abs(mb.get("H", 0)) < 1e-9:
            continue
        h = mb["H"]
        row = {"reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id), "compartments": ",".join(sorted(cmps)),
               "bounds": str(r.bounds), "H_imbalance_model_formulas": h, "H_imbalance_DB_formulas": h_balance_db(r),
               "gpr": r.gene_reaction_rule[:60], "equation_before": r.build_reaction_string()[:200]}
        if cmps == {compartment}:
            r.add_metabolites({hp: -h})
            r.notes["h_rebalanced"] = f"rebalance_h_compartment({compartment}): H+ coef {-h:+g} (model formulas)"
            row.update(action="rebalanced", H_added_to_coef=-h, equation_after=r.build_reaction_string()[:200])
        else:
            row.update(action="listed_only(multi-compartment)")
        rows.append(row)
    return rows


def constraint_evidence(model, rid, forbidden_sign):
    """Independent evidence for forbidding the direction `forbidden_sign` (+1 forward / -1 reverse in the
    stored orientation) of reaction `rid`. Returns a dict; no decision and no ATP value is used."""
    r = model.reactions.get_by_id(rid)
    b = rid.rsplit("_", 1)[0]
    db = load_modelseed_reactions()
    ev = {"reaction": rid, "kbase_id": r.notes.get("kbase_id", rid), "forbidden": "forward" if forbidden_sign > 0 else "reverse",
          "gpr": r.gene_reaction_rule, "n_genes": len(r.genes), "equation": r.build_reaction_string(True)[:200]}
    row = db.get(b)
    ev["in_modelseed_db"] = bool(row)
    ev["db_reversibility"] = row["rev"] if row else ""
    ev["db_obsolete"] = row["obsolete"] if row else ""
    ev["db_supports_constraint"] = None
    if row and row["rev"] in (">", "<"):
        o = _orientation_vs_db(r, row["stoich"])
        if o:
            allowed = row["rev"] if o == 1 else _flip(row["rev"])
            ev["db_allowed_direction_in_model_orientation"] = allowed
            ev["db_supports_constraint"] = (allowed == ">" and forbidden_sign < 0) or (allowed == "<" and forbidden_sign > 0)
            ev["db_contradicts_constraint"] = not ev["db_supports_constraint"]
    ev["ferredoxin_dependent"] = any(base_id(m) in ("cpd11620", "cpd11621") for m in r.metabolites)
    ev["formula_less_species"] = ";".join(sorted(m.id for m in r.metabolites if not _formula_ok(m.formula)))
    ev["custom_namespace_species"] = ";".join(sorted(m.id for m in r.metabolites if not base_id(m).startswith("cpd")))
    try:
        mb = r.check_mass_balance() if all(_formula_ok(m.formula) for m in r.metabolites) else None
    except Exception:
        mb = None
    ev["mass_balance_model_formulas"] = json.dumps(mb) if mb is not None else "unknown_formula"
    ev["H_balance_DB_formulas"] = h_balance_db(r)
    return ev


def atp_from_nothing_by_compartment(model, compartments=None, tol=1e-6, top=12):
    """ATP hydrolysis maximised with NO carbon in every compartment that has ATP, ADP, Pi, H2O and H+
    species, aerobic and anaerobic, H+ exchange open (CFCMM convention) and closed. Any value > tol is
    ATP from nothing. Returns rows (with the parsimonious route for offenders)."""
    if compartments is None:
        compartments = sorted({m.compartment for m in model.metabolites
                               if all(f"{c}_{m.compartment}" in model.metabolites for c in (ATP, ADP, PI, H2O, HPLUS))})
    rows = []
    for cmp_ in compartments:
        for aerobic in (True, False):
            for hx in (True, False):
                r = atp_yield(model, None, aerobic, pfba=True, compartment=cmp_, h_exchange=hx, top=top)
                v = r.get("yield_")
                row = {"compartment": cmp_, "aerobic": aerobic, "H+_exchange_open": hx, "max_ATP_no_carbon": v,
                       "status": r.get("status"),
                       "pass": (v is not None and v == v and v <= tol)}
                if not row["pass"]:
                    row["route"] = " | ".join(f"{e['reaction']}:{e['flux']}" for e in r.get("energy_fluxes", []))
                rows.append(row)
    return rows


REDOX_DRAIN_PAIRS = [  # (reduced, oxidised, H+ released with the oxidised form)
    ("cpd00004", "cpd00003", True), ("cpd00005", "cpd00006", True), ("cpd15291", "cpd15290", False),
    ("cpd15561", "cpd15560", False), ("cpd11665", "cpd11669", False), ("cpd00982", "cpd00015", False),
]
REDOX_EXPORTS = {"cpd11640": "H2", "cpd00047": "formate"}


def redox_creation_report(model, tol=1e-6):
    """Electron creation from nothing. With NO carbon (ATP-test base medium), aerobic and anaerobic, CO2 uptake
    open (CFCMM convention) and closed: maximise (1) a test drain of each reduced carrier present
    (NAD(P)H, ubiquinol-6/-8, generic QH2, FADH2 in every compartment: X_red -> X_ox (+H+)), (2) secretion of
    H2 and formate. Every value must be 0: reducing equivalents need an electron donor and the medium has no
    organic donor. Returns rows (pFBA route for offenders)."""
    rows = []
    tests = []
    for red, ox, h in REDOX_DRAIN_PAIRS:
        for m in model.metabolites:
            if base_id(m) == red and f"{ox}_{m.compartment}" in model.metabolites:
                tests.append(("drain", m.id, f"{ox}_{m.compartment}", h))
    for cpd, nm in REDOX_EXPORTS.items():
        if _exchange_for(model, cpd) is not None:
            tests.append(("export", cpd, nm, None))
    for kind, a, b, h in sorted(tests, key=lambda x: (x[0], x[1])):
        for aerobic in (True, False):
            for co2 in (True, False):
                with model:
                    relax_maintenance(model)
                    for r in model.reactions:
                        if r.id.startswith("bio") or "biomass" in (r.name or "").lower():
                            r.bounds = (0, 0)
                    media = atp_test_media(None, aerobic)
                    if not co2:
                        media["cpd00011"] = (0, 1000)
                    apply_media(model, media)
                    if kind == "drain":
                        t = Reaction("TEST_reductant_drain")
                        st = {model.metabolites.get_by_id(a): -1, model.metabolites.get_by_id(b): 1}
                        hid = f"{HPLUS}_{a.rsplit('_', 1)[-1]}"
                        if h and hid in model.metabolites:
                            st[model.metabolites.get_by_id(hid)] = 1
                        t.add_metabolites(st)
                        t.bounds = (0, 1000)
                        model.add_reactions([t])
                        obj = t
                        label = f"drain {a} -> {b}"
                    else:
                        obj = _exchange_for(model, a)
                        label = f"export {b} ({a})"
                    model.objective = model.problem.Objective(obj.flux_expression, direction="max")
                    v = model.slim_optimize(error_value=float("nan"))
                    route = ""
                    if v == v and v > tol:
                        obj.bounds = (min(v, 1.0), min(v, 1.0)) if kind == "drain" else obj.bounds
                        if kind == "export":
                            obj.lower_bound = min(v, 1.0)
                        model.objective = model.problem.Objective(0)
                        try:
                            f = cobra.flux_analysis.pfba(model, fraction_of_optimum=1.0).fluxes
                            route = " ".join(f"{k}:{round(float(x), 3)}" for k, x in f.items()
                                             if abs(x) > 1e-7 and k != "TEST_reductant_drain")[:1500]
                        except Exception as e:  # pragma: no cover
                            route = f"pfba failed: {e}"
                rows.append({"test": label, "aerobic": aerobic, "CO2_uptake_open": co2,
                             "max_flux_no_carbon": None if v != v else round(float(v), 6),
                             "pass": (v != v) or v <= tol, "route": route})
    return rows


def electron_count(formula, charge):
    """Electrons released on complete oxidation to CO2, H2O, NH3, phosphate and sulfate:
    e = 4C + H - 2O - 3N + 5P + 6S - charge (protonation-invariant). None if the formula is unusable."""
    if not _formula_ok(formula):
        return None
    el = {}
    for sym, n in re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", formula):
        el[sym] = el.get(sym, 0.0) + (float(n) if n else 1.0)
    return (4 * el.get("C", 0) + el.get("H", 0) - 2 * el.get("O", 0) - 3 * el.get("N", 0)
            + 5 * el.get("P", 0) + 6 * el.get("S", 0) - (charge or 0)), el


_DB_CHARGE = {}


def db_formula_charge(cpd):
    """(formula, charge) from the local ModelSEED DB (None, None if absent)."""
    if not _DB_CHARGE:
        csv.field_size_limit(10 ** 9)
        for f in sorted([f for f in glob.glob(os.path.join(MSDB_DIR, "compound_*.tsv")) if re.search(r"compound_\d+\.tsv$", f)]):
            with open(f) as fh:
                rd = csv.reader(fh, delimiter="\t")
                hdr = next(rd)
                i, j = hdr.index("formula"), hdr.index("charge")
                for row in rd:
                    if len(row) > j:
                        try:
                            q = int(float(row[j]))
                        except ValueError:
                            q = None
                        _DB_CHARGE[row[0]] = (row[i], q)
    return _DB_CHARGE.get(cpd, (None, None))


def nadh_po(model, compartment="m0", kos=()):
    """Max ATP (c0 hydrolysis) per NADH supplied in `compartment` with no carbon, aerobic: a test source
    NAD+ + H+ -> NADH fixed at 1. This is the network's own best P/O for that NADH; used (halved: per
    electron) as the coefficient of the electron-based ATP ceiling."""
    with model:
        atp_rxn, sign, _ = _setup_atp_problem(model, None, True, 1.0, kos)
        t = Reaction("TEST_NADH_source")
        t.add_metabolites({model.metabolites.get_by_id(f"{NAD}_{compartment}"): -1,
                           model.metabolites.get_by_id(f"{HPLUS}_{compartment}"): -1,
                           model.metabolites.get_by_id(f"{NADH}_{compartment}"): 1})
        t.bounds = (1, 1)
        model.add_reactions([t])
        v = model.slim_optimize(error_value=float("nan"))
    return v


def carbon_exchanges(model, carbon_count=None, skip=("cpd00011", "cpd00242", "cpd01476")):
    """[(exchange reaction, cpd base id, C atoms, metabolite)] for single-metabolite e0 exchanges whose species
    has a usable formula with carbon (inorganic carbon CO2/H2CO3/HCO3- skipped). carbon_count(met) may
    override the formula count (e.g. polymer units); return None there to skip."""
    out = []
    for r in sorted(model.boundary, key=lambda x: x.id):
        if len(r.metabolites) != 1:
            continue
        met = next(iter(r.metabolites))
        if met.compartment != "e0" or base_id(met) in skip:
            continue
        if carbon_count is not None:
            c = carbon_count(met)
        else:
            c = met.elements.get("C", 0) if _formula_ok(met.formula) else None
        if not c:
            continue
        out.append((r, base_id(met), float(c), met))
    return out


def substrate_ceiling(met, nC, po_e, pseudo=None):
    """Electron-based upper bound on ATP per molecule: po_e * e + 0.5 * nC + nP
    (all electrons at the best P/O of the network + at most one substrate-level ATP per 2 C (PGK/PK/SCS
    class) + one per phosphate group carried in). DB formula/charge for cpd ids, else the model formula with
    charge 0 (pseudo-compounds). Polymers counted per monomer unit (nC from the caller's carbon counter differs
    from the formula's C): electrons and P are scaled by nC / formula C. Returns (ceiling, electrons) or
    (None, None) when no usable formula gives a positive electron count (R-group / oligomer formulas)."""
    b = base_id(met)
    f, q = (pseudo or {}).get(met.id, (None, None))
    cands = []
    if f is not None:
        cands.append((f, q))
    if b.startswith("cpd"):
        cands.append(db_formula_charge(b))
    cands.append((met.formula, 0))
    for f, q in cands:
        ec = electron_count(f, q)
        if ec is None:
            continue
        e, el = ec
        fc = el.get("C", 0)
        if fc <= 0:
            continue
        scale = nC / fc if abs(fc - nC) > 1e-9 else 1.0
        e, n_p = e * scale, el.get("P", 0) * scale
        if e <= 0:
            continue
        return po_e * e + 0.5 * nC + n_p, e
    return None, None


def carbon_balance_cc(model, fluxes, carbon_count=None, tol=1e-6):
    """carbon_balance() with an optional carbon counter (e.g. polymer units); returns (C in - C out, unknown)."""
    if carbon_count is None:
        return carbon_balance(model, fluxes, tol)
    c_in, c_out, unknown = 0.0, 0.0, []
    for r in model.boundary:
        v = fluxes[r.id]
        if abs(v) < tol or len(r.metabolites) != 1:
            continue
        met = next(iter(r.metabolites))
        n = carbon_count(met)
        if n is None:
            unknown.append(met.id)
            continue
        flow = -v * r.metabolites[met]            # > 0 = secretion for 'met ->' exchanges (coef -1)
        if flow < 0:
            c_in += -flow * n
        else:
            c_out += flow * n
    return round(c_in - c_out, 4) + 0.0, ";".join(unknown)


def atp_per_carbon_scan(model, po_e, aerobic_list=(True, False), carbon_count=None, flag_atp_per_c=5.5,
                        tol=1e-6, kos=(), pseudo=None, only=None):
    """Per-exchange ATP-per-carbon scan (review recommendation): every carbon exchange, uptake fixed at 1 (relaxed
    to 0..1 if infeasible), CFCMM ATP-test medium, max ATP hydrolysis in c0. One LP set-up, bounds toggled per
    exchange (fast). Flags: ATP/C > flag_atp_per_c; carbon balance (C in - C out over boundaries, at the optimum
    vertex) < -tol; ATP above the electron-based ceiling (substrate_ceiling). violation = C_balance < -tol, or
    ATP/C > flag_atp_per_c AND ATP > ceiling (a substrate more reduced than glucose, e.g. a fatty acid, may
    exceed 5.5 ATP/C legitimately; then the ceiling decides), or ATP > ceiling. Returns rows."""
    exs = [x for x in carbon_exchanges(model, carbon_count) if only is None or x[1] in only]
    rows = []
    for aerobic in aerobic_list:
        with model:
            atp_rxn, sign, _ = _setup_atp_problem(model, None, aerobic, 1.0, kos)
            for ex, cpd, nC, met in exs:
                if cpd in ATP_TEST_BASE or cpd == O2:
                    continue
                old = ex.bounds
                coef = ex.metabolites[met]          # EX_: met -> (coef -1): uptake = negative flux
                up_lb = (-1.0, -1.0) if coef < 0 else (1.0, 1.0)
                ex.bounds = up_lb
                sol = model.optimize()
                status = sol.status
                used = 1.0
                if status != "optimal":
                    ex.bounds = (-1.0, 0.0) if coef < 0 else (0.0, 1.0)
                    sol = model.optimize()
                    status = "not_catabolized" if sol.status == "optimal" else sol.status
                    used = abs(float(sol.fluxes[ex.id])) if sol.status == "optimal" else 0.0
                ex.bounds = old
                if sol.status != "optimal":
                    rows.append({"exchange": ex.id, "cpd": cpd, "name": met.name, "aerobic": aerobic, "status": status})
                    continue
                atp = sign * float(sol.fluxes[atp_rxn.id])
                cb, unk = carbon_balance_cc(model, sol.fluxes, carbon_count)
                y = atp / used if used > 1e-9 else 0.0
                ceil_, e = substrate_ceiling(met, nC, po_e, pseudo)
                per_c = y / nC
                v_c = cb < -tol
                v_ceiling = ceil_ is not None and y > ceil_ + tol
                v_flag = per_c > flag_atp_per_c + tol
                rows.append({"exchange": ex.id, "cpd": cpd, "name": met.name, "aerobic": aerobic, "status": status,
                             "C_atoms": nC, "electrons": e, "ATP_per_molecule": round(y, 6),
                             "ATP_per_C": round(per_c, 6), "electron_ceiling": None if ceil_ is None else round(ceil_, 4),
                             "C_balance": cb, "unknown_formula_secreted": unk,
                             "flag_ATP_per_C_gt_%g" % flag_atp_per_c: v_flag, "flag_C_balance_negative": v_c,
                             "flag_above_electron_ceiling": v_ceiling,
                             "violation": bool(v_c or v_ceiling or (v_flag and (ceil_ is None or y > ceil_ + tol)))})
    return rows


def joint_screens(model, po_e, carbon_count=None, uptake=1.0, kos=(), pseudo=None, aerobic=True):
    """Two cheap LPs over ALL carbon exchanges at once (each uptake 0..`uptake`), used inside the gapfill
    bisection where a per-exchange scan is too slow:
      atp_excess   = max  ATP - sum_i ceiling_i * uptake_i      (> 0: some substrate OR co-fed combination
                                                                beats its electron ceiling, e.g. the round-1
                                                                acetate 'synergy')
      carbon_excess = max  sum_i C_i * (secretion_i - uptake_i)  (> 0: carbon created; C_i from carbon_count;
                                                                CO2/HCO3- are included in the sum)
    Returns {'atp_excess': x, 'carbon_excess': y}."""
    exs = [x for x in carbon_exchanges(model, carbon_count) if x[1] not in ATP_TEST_BASE and x[1] != O2]
    out = {}
    with model:
        atp_rxn, sign, _ = _setup_atp_problem(model, None, aerobic, 1.0, kos)
        coefs = {(atp_rxn.forward_variable if sign > 0 else atp_rxn.reverse_variable): 1.0}
        for ex, cpd, nC, met in exs:
            c = ex.metabolites[met]
            ex.bounds = (-uptake, max(ex.upper_bound, 0)) if c < 0 else (min(ex.lower_bound, 0), uptake)
            ceil_, _ = substrate_ceiling(met, nC, po_e, pseudo)
            if ceil_ is None:
                ex.bounds = (0, ex.upper_bound) if c < 0 else (ex.lower_bound, 0)
                continue
            upv = ex.reverse_variable if c < 0 else ex.forward_variable
            coefs[upv] = coefs.get(upv, 0.0) - ceil_
        model.objective = model.problem.Objective(0, direction="max")
        model.objective.set_linear_coefficients(coefs)
        v = model.slim_optimize(error_value=float("nan"))
        out["atp_excess"] = None if v != v else round(float(v), 6)
        coefs = {}
        # inorganic carbon (CO2 / H2CO3 / HCO3-; CO2 uptake is open in the CFCMM test medium) counts too
        inorg = [x for x in carbon_exchanges(model, carbon_count, skip=()) if x[1] in ("cpd00011", "cpd00242", "cpd01476")]
        for ex, cpd, nC, met in exs + inorg:
            c = ex.metabolites[met]
            sec, upv = (ex.forward_variable, ex.reverse_variable) if c < 0 else (ex.reverse_variable, ex.forward_variable)
            coefs[sec] = coefs.get(sec, 0.0) + nC
            coefs[upv] = coefs.get(upv, 0.0) - nC
        model.objective = model.problem.Objective(0, direction="max")
        model.objective.set_linear_coefficients(coefs)
        v = model.slim_optimize(error_value=float("nan"))
        out["carbon_excess"] = None if v != v else round(float(v), 6)
    return out


def audit_ppi_energy(model, compartments=None, max_iter=50, protect=(), tol=1e-6):
    """Round 2: no ATP may be made from pyrophosphate. With NO carbon (aerobic), a free test source of PPi in
    `compartment` must not support ATP hydrolysis in c0: PPi hydrolysis energy is only recoverable through a
    PPi-dependent kinase (PPi-PFK, PPDK), and none has gene evidence in P. chrysosporium. Offending routes
    (e.g. ATP sulfurylase reverse + ADP sulfurylase forward = ADP + PPi -> ATP + Pi; PPi-PFK + FBPase) are
    broken with the audit_energy_cycles fix priority (ModelSEED DB direction first). Mutates model; log rows."""
    if compartments is None:
        compartments = sorted({m.compartment for m in model.metabolites if base_id(m) == PPI})
    log = []
    it = 0
    for cmp_ in compartments:
        pid = f"{PPI}_{cmp_}"
        if pid not in model.metabolites:
            continue
        while it < max_iter:
            with model:
                atp_rxn, sign, _ = _setup_atp_problem(model, None, True, 1.0, ())
                t = Reaction("TEST_PPi_source")
                t.add_metabolites({model.metabolites.get_by_id(pid): 1})
                t.bounds = (0, 1)
                model.add_reactions([t])
                vmax = model.slim_optimize(error_value=float("nan"))
                fl = None
                if vmax == vmax and vmax > tol:
                    atp_rxn.bounds = (vmax, vmax) if sign > 0 else (-vmax, -vmax)
                    model.objective = model.problem.Objective(0)
                    fl = cobra.flux_analysis.pfba(model, fraction_of_optimum=1.0).fluxes.drop("TEST_PPi_source")
            if vmax != vmax or vmax <= tol:
                log.append({"iter": it, "condition": f"ppi_energy:{pid}", "atp_before": 0.0 if vmax == vmax else "infeasible",
                            "action": "clean"})
                break
            pick = _choose_fix(model, fl, set(protect))
            if pick is None:
                log.append({"iter": it, "condition": f"ppi_energy:{pid}", "atp_before": vmax, "action": "no_candidate"})
                break
            r, sgn, cat = pick
            before = r.bounds
            if sgn > 0:
                r.upper_bound = 0
            else:
                r.lower_bound = 0
            route = [f"{k}:{round(float(v), 3)}" for k, v in fl.items() if abs(v) > 1e-7
                     and not model.reactions.get_by_id(k).boundary]
            log.append({"iter": it, "condition": f"ppi_energy:{pid}", "atp_before": round(float(vmax), 4),
                        "reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id),
                        "action": "forbid_forward" if sgn > 0 else "forbid_reverse", "category": cat,
                        "bounds_before": str(before), "bounds_after": str(r.bounds),
                        "equation": r.build_reaction_string()[:200], "route_size": len(route),
                        "route": " ".join(route)[:1500]})
            it += 1
    return log
