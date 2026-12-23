"""Build the machine-readable claims of the paper from claims.yaml.

    python jsr-paper/claims/build_claims.py            write the files
    python jsr-paper/claims/build_claims.py --check    compare them with the paper as it stands, write nothing

Every quote must occur in main.tex exactly once, character for character; otherwise the build stops and names it.
Sources are pinned: the address holds the last commit that changed the file, and the SHA-256 of its bytes is stored.
main.tex and the files behind a claim must therefore be committed before a build.

Writes  claims.grits.jsonld  pygrits bundle: the quotes with their place in main.tex, and each claim derived from them
        claims.mp.jsonld     micropublication: the argument, that is claims, support, qualifiers, data and methods
        CLAIMS.md            the same for reading
Needs pygrits (github.com/phzwart/pygrits), pyyaml and rdflib.
"""
import hashlib, inspect, json, pathlib, re, subprocess, sys
import yaml, rdflib
import pygrits
from pygrits import resources  # noqa: F401  (ships context and schema)

HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / "trace"))
import trace_numbers as TN
REPO = "https://raw.githubusercontent.com/phzwart/design_summary"
MAIN = "jsr-paper/main.tex"
AGENT = "claude-opus-5-6 via Claude chat, for P. H. Zwart"
PKG = pathlib.Path(pygrits.__file__).parent
ROLES = {"main": "Main claim", "step": "Main argument", "evidence": "Evidence", "side": "Side arguments", "observation": "Side observations"}
BASIS = ("proven", "simulated", "measured", "cited", "conjectured")
sha = lambda b: hashlib.sha256(b).hexdigest()
git = lambda *a: subprocess.run(["git", "-C", str(ROOT), *a], capture_output=True, text=True, check=True).stdout.strip()


def pinned(path):
    if git("status", "--porcelain", "--", path): sys.exit(f"{path}: commit this file first")
    return {"uri": f"{REPO}/{git('log', '-1', '--format=%H', '--', path)}/{path}", "sha256": sha((ROOT / path).read_bytes())}


def locate(text, quote, who):
    n = text.count(quote)
    if n != 1: sys.exit(f"{who}: quote found {n} times in {MAIN}: {quote[:90]}")
    i = text.index(quote); j = i + len(quote)
    return i, {"@type": "oa:TextQuoteSelector", "exact": quote, "prefix": text[max(0, i - 40):i], "suffix": text[j:j + 40]}


def plain(path):
    raw = subprocess.run(["pdftotext", str(path), "-"], capture_output=True, text=True).stdout if path.suffix == ".pdf" else path.read_text()
    return re.sub(r"\s+", " ", raw.replace("-\n", ""))


def check_source(key, s):
    """Compare a quote with the local copy of the paper; False if there is no local copy."""
    assert len(s["quote"].split()) < 15, key
    f = next(iter((HERE / "sources").glob(key + ".*")), None)
    if f is None: return False
    if sha(f.read_bytes()) != s["sha256"]: sys.exit(f"{key}: sources/{f.name} is not the file that was quoted")
    if s["quote"] not in plain(f): sys.exit(f"{key}: quote not found in sources/{f.name}")
    return True


def section(text, i):
    if text.rfind("\\begin{abstract}", 0, i) > text.rfind("\\end{abstract}", 0, i): return "Abstract"
    s = [m for m in re.finditer(r"\\(section|subsection)\{([^}]*)\}", text[:i])]
    return s[-1].group(2) if s else ""


def build():
    C = yaml.safe_load((HERE / "claims.yaml").read_text()); ids = [c["id"] for c in C]; assert len(set(ids)) == len(ids)
    text = (ROOT / MAIN).read_text(); src = pinned(MAIN); bib = (HERE.parent / "references.bib").read_text()
    doi = {}
    for key, body in re.findall(r"@\w+\{([^,\s]+),(.*?)(?=\n@|\Z)", bib, re.S):
        m = re.search(r"doi\s*=\s*\{([^}]*)\}", body, re.I); doi[key] = m.group(1) if m else None
    blocks = {fn.__name__: (fn, script) for fn, _, script, _ in TN.BLOCKS}
    plan = {"@id": "plan:claims", "@type": "prov:Plan", "name": "Claims of the paper, quoted from its source", "agent": AGENT,
            "prompt_digest": sha((HERE / "claims.yaml").read_bytes()), "schema_digest": sha((PKG / "schema.json").read_bytes())}
    grits, mp, files, rows = [plan], [], {}, []

    def file_node(path, kind):
        k = kind + ":" + re.sub(r"[^A-Za-z0-9._-]", "-", path)
        if k not in files:
            files[k] = pinned(path); grits.append({"@id": k, "@type": "prov:Entity", "plan": "plan:claims", "summary": path, "source": files[k]})
            mp.append({"@id": k, "@type": "mp:Data" if kind == "data" else "mp:Method", "name": path})
        return k

    refs = {}
    for c in C:
        assert c["role"] in ROLES and set(c["basis"]) <= set(BASIS), c["id"]
        assert set(c.get("supports", []) + c.get("limits", [])) <= set(ids), c["id"]
        me = "claim:" + c["id"]; node = {"@id": me, "@type": "mp:Claim" if c["role"] == "main" else "mp:Statement", "statement": c["text"],
              "role": "gms:role-" + c["role"], "basis": ["gms:basis-" + b for b in c["basis"]]}
        quoted = []
        for tag, key in (("q", "quotes"), ("c", "caveats")):
            for n, q in enumerate(c.get(key, []), 1):
                i, sel = locate(text, q, c["id"]); e = f"evi:{c['id']}.{tag}{n}"
                grits.append({"@id": e, "@type": "prov:Entity", "plan": "plan:claims", "how": "quote", "agent": AGENT, "source": src,
                              "target": {"hasSource": src["uri"], "selector": sel}})
                a = {"@id": e, "statement" if tag == "c" else "value": q, "@type": "mp:Qualifier" if tag == "c" else "mp:ArticleText"}
                if tag == "q": a["represents"] = me; quoted.append(e)
                else: node.setdefault("qualifiedBy", []).append(e)
                mp.append(a); rows.append((c["id"], tag, q, text[:i].count("\n") + 1, section(text, i)))
        grits.append({"@id": f"act:{c['id']}", "@type": "prov:Activity", "plan": "plan:claims", "kind": "derivation", "performed_by": AGENT, "used": quoted, "generated": [me]})
        grits.append({"@id": me, "@type": "prov:Entity", "plan": "plan:claims", "how": "derived", "agent": AGENT, "summary": c["text"],
                      "rationale": "Restates the quoted passages in one plain sentence."})
        for b in c.get("checks", []):
            fn, script = blocks[b]; s = inspect.getsource(fn)
            for f in dict.fromkeys(re.findall(r'csv\("([^"]+)"\)', s)): node.setdefault("supportedByData", []).append(file_node("results/" + f, "data"))
            for f in dict.fromkeys(re.findall(r'log\("([^"]+)"\)', s)): node.setdefault("supportedByData", []).append(file_node("results/logs/" + f, "data"))
            node.setdefault("supportedByMethod", []).append(file_node(script, "script"))
        for k in ("supportedByData", "supportedByMethod"):
            if k in node: node[k] = list(dict.fromkeys(node[k]))
        for k in c.get("cites", []):
            assert k in doi, k; refs[k] = doi[k]; node.setdefault("referencedBy", []).append("ref:" + k)
        for k in c.get("reframes", []):
            assert k in doi, k; refs[k] = doi[k]; node.setdefault("qualifies", []).append("evi:src." + k)
        if c.get("supports"): node["supports"] = ["claim:" + k for k in c["supports"]]
        if c.get("limits"): node["qualifies"] = node.get("qualifies", []) + ["claim:" + k for k in c["limits"]]
        mp.append(node)
    S = yaml.safe_load((HERE / "sources.yaml").read_text()); assert set(S) == set(refs), set(S) ^ set(refs)
    seen = 0
    for k, s in S.items():
        used = ["claim:" + c["id"] for c in C if k in c.get("cites", [])]; e = "evi:src." + k
        if "result" in s:
            assert not used, f"{k}: a paper that is reframed cannot support a claim"
            mp.append({"@id": e, "@type": "mp:ReferencedStatement", "statement": s["result"], "referencedBy": ["ref:" + k]})
        if "quote" in s:
            seen += check_source(k, s)
            grits.append({"@id": e, "@type": "prov:Entity", "plan": "plan:claims", "how": "quote", "agent": AGENT, "summary": s["via"], "source": {"uri": s["uri"], "sha256": s["sha256"]},
                          "target": {"hasSource": s["uri"], "selector": {"@type": "oa:TextQuoteSelector", "exact": s["quote"]}}})
            if "result" not in s: mp.append({"@id": e, "@type": "mp:ReferencedStatement", "statement": s["quote"], "referencedBy": ["ref:" + k], "supports": used})
        else:
            grits.append({"@id": e, "@type": "prov:Entity", "plan": "plan:claims", "how": "unknown", "agent": AGENT, "summary": (f"Candidate passage, not yet compared with the file at {s['uri']}: \"{s['candidate']}\". " if "candidate" in s
                          else "Passage still to be quoted. ") + "Needed: " + s["needs"]})
    print(sum("quote" in s for s in S.values()), "of", len(S), "papers built on are quoted;", seen, "checked against a local copy")
    for k, d in refs.items(): mp.append({"@id": "ref:" + k, "@type": "mp:Reference", "citation": k, **({"sameAs": "https://doi.org/" + d} if d else {})})
    mp += [{"@id": f"gms:role-{k}", "@type": "skos:Concept", "prefLabel": v, "inScheme": "gms:roles"} for k, v in ROLES.items()]
    mp += [{"@id": f"gms:basis-{k}", "@type": "skos:Concept", "prefLabel": k, "inScheme": "gms:bases"} for k in BASIS]
    mp.insert(0, {"@id": "mpub:design-summary", "@type": "mp:Micropublication", "name": "The geometry of mapping and search in probe-based imaging",
                  "argues": "claim:main", "hasSupportGraphElement": ["claim:" + c["id"] for c in C if c["role"] != "main"], "wasDerivedFrom": src["uri"]})
    ref = lambda i: {"@id": i, "@type": "@id"}
    ctx = {"mp": "http://purl.org/mp/", "prov": "http://www.w3.org/ns/prov#", "skos": "http://www.w3.org/2004/02/skos/core#", "schema": "http://schema.org/",
           "owl": "http://www.w3.org/2002/07/owl#", "gms": "https://github.com/phzwart/design_summary/tree/main/jsr-paper/claims#",
           "name": "schema:name", "statement": "mp:statement", "value": "mp:value", "citation": "mp:citation", "prefLabel": "skos:prefLabel",
           "role": ref("gms:role"), "basis": ref("gms:basis"), "inScheme": ref("skos:inScheme"), "sameAs": ref("owl:sameAs"), "wasDerivedFrom": ref("prov:wasDerivedFrom"),
           **{k: ref("mp:" + k) for k in ("argues", "hasSupportGraphElement", "supports", "qualifies", "qualifiedBy", "represents", "supportedByData", "supportedByMethod", "referencedBy")}}
    gctx = json.loads((PKG / "context.jsonld").read_text())["@context"]
    G = {"@context": gctx, "@graph": grits}; M = {"@context": ctx, "@graph": mp}
    return C, G, M, rows, src, S


def test(C, G, M, src):
    """The bundle passes pygrits; both graphs load as RDF and join: every claim leads to a quote in the hashed file."""
    p = HERE / ".tmp.jsonld"; p.write_text(json.dumps(G))
    try: pygrits.validate(pygrits.load(p))
    finally: p.unlink()
    g = rdflib.Graph(); g.parse(data=json.dumps(G), format="json-ld"); g.parse(data=json.dumps(M), format="json-ld")
    q = """PREFIX mp: <http://purl.org/mp/> PREFIX oa: <http://www.w3.org/ns/oa#>
           SELECT ?c ?x ?s WHERE { ?e mp:represents ?c . ?e oa:hasTarget ?t . ?t oa:hasSource ?s . ?t oa:hasSelector/oa:exact ?x }"""
    R = list(g.query(q)); text = (ROOT / MAIN).read_text()
    assert {str(r.c) for r in R} == {"claim:" + c["id"] for c in C}, "a claim has no quote"
    assert all(str(r.x) in text and str(r.s) == src["uri"] for r in R)
    return len(R), len(g)


def readable(C, rows, src, S):
    by = {}
    for i, tag, q, line, sec in rows: by.setdefault((i, tag), []).append((q, line, sec))
    out = ["# Claims of the paper", "", "Written by `build_claims.py` from `claims.yaml`; do not edit. Quotes are verbatim from the LaTeX source of the paper "
           f"([`main.tex` at the quoted version]({src['uri']}), SHA-256 `{src['sha256'][:16]}…`).", ""]
    for r, title in ROLES.items():
        out += [f"## {title}", ""]
        for c in (c for c in C if c["role"] == r):
            out += [f"### {c['id']}", "", c["text"], "", f"*Known by:* {', '.join(c['basis'])}." + (f" *Supports:* {', '.join(c['supports'])}." if c.get("supports") else "")
                    + (f" *Limits:* {', '.join(c['limits'])}." if c.get("limits") else "") + (f" *Reads in a new light:* {', '.join(c['reframes'])}." if c.get("reframes") else ""), ""]
            for tag, lab in (("q", "Quote"), ("c", "Caveat")):
                for q, line, sec in by.get((c["id"], tag), []): out += [f"> **{lab}**, {sec}, line {line}:", ">", "> ```latex", "> " + q, "> ```", ""]
            foot = ([f"number checks {', '.join('`' + b + '`' for b in c['checks'])}"] if c.get("checks") else []) + ([f"references {', '.join(c['cites'])}"] if c.get("cites") else [])
            if foot: out += ["Backed by " + "; ".join(foot) + ".", ""]
    out += ["## Papers on which a claim is built", "", "| Paper | Claim | What it has to say | Passage |", "|---|---|---|---|"]
    for k, s in S.items(): out.append(f"| {k} | {', '.join([c['id'] for c in C if k in c.get('cites', [])] + [c['id'] + ' (reframed)' for c in C if k in c.get('reframes', [])])} | {s['needs']}{' Result: ' + s['result'] if 'result' in s else ''} | " + (f"\"{s['quote']}\" ([source]({s['uri']}))" if "quote" in s else f"to confirm: \"{s['candidate']}\" ([source]({s['uri']}))" if "candidate" in s else "open") + " |")
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    C, G, M, rows, src, S = build(); n, t = test(C, G, M, src)
    files = {"claims.grits.jsonld": json.dumps(G, indent=1, ensure_ascii=False) + "\n", "claims.mp.jsonld": json.dumps(M, indent=1, ensure_ascii=False) + "\n", "CLAIMS.md": readable(C, rows, src, S)}
    if "--check" in sys.argv:
        old = [f for f, s in files.items() if not (HERE / f).exists() or (HERE / f).read_text() != s]
        if old: sys.exit("out of date, build again: " + ", ".join(old))
    else:
        for f, s in files.items(): (HERE / f).write_text(s)
    print(f"{len(C)} claims, {n} quotes and {len(rows) - n} caveats found verbatim, {t} triples")
