import json,sys,urllib.request,urllib.parse
for doi in sys.argv[1:]:
    url="https://api.openalex.org/works/doi:"+urllib.parse.quote(doi,safe="/")
    try: d=json.load(urllib.request.urlopen(url,timeout=30))
    except Exception as e: print("ERR",doi,e); continue
    inv=d.get("abstract_inverted_index")
    src=((d.get("primary_location") or {}).get("source") or {}).get("display_name")
    print("##",doi,"|",d.get("title"),"|",d.get("publication_year"),"|",src,"|",[a["author"]["display_name"] for a in d.get("authorships",[])][:14],"|",d.get("ids",{}).get("pmid"))
    if inv:
        pos={p:w for w,ps in inv.items() for p in ps}
        print(" ".join(pos[i] for i in sorted(pos)))
    else: print("no abstract")
    print()
