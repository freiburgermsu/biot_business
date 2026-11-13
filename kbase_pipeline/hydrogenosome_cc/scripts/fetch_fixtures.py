"""READ-ONLY fetch of the KBase objects used by the hydrogenosome module (cached JSON).

Never writes to KBase; the token is read inside biot_model_tools._kbase_api() and never printed.
"""
import os
import sys
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(os.path.dirname(ROOT), "atp_harness"))
import biot_model_tools as bt  # noqa: E402

CACHE = os.path.join(ROOT, "cache")
REFS = ["255060/34/1",   # Caesom1 default_temp draft (C. churrovis fixture)
        "25992/306/1",   # iNlan20_KBase1 (Neocallimastix lanati, hydrogenosome m0)
        "12998/5/7",     # NewKBaseModelTemplates/Fungi (gapfill pool)
        "251530/2/2"]    # CFCMM core model (directions for restore_directions)

if __name__ == "__main__":
    for ref in REFS:
        src = os.path.join(bt.CACHE_DIR, ref.replace("/", "_") + ".json")
        dst = os.path.join(CACHE, ref.replace("/", "_") + ".json")
        if os.path.exists(dst):
            print("cached", ref)
            continue
        if os.path.exists(src):          # reuse the atp_harness cache (same read-only object)
            shutil.copyfile(src, dst)
            print("copied", ref)
            continue
        d = bt.fetch_kbase_object(ref, cache_dir=CACHE)
        print("fetched", ref, d["info"][1], d["info"][2])
