"""Link every citation in the paper to a passage of the work it cites.

    python jsr-paper/claims/build_citations.py            write the files
    python jsr-paper/claims/build_citations.py --check    compare them with the paper as it stands, write nothing

Each pair of a citing sentence and a cited work becomes one entry. The passages come from sources.yaml (papers behind a
claim) and background.yaml (all others); a cited work in neither, or an entry that is not cited, stops the build.
A quote is compared with the copy in sources/ where there is one. main.tex must be committed first.

Writes  citations.grits.jsonld  pygrits bundle: the citing sentence, the passage, and the link between them
        CITATIONS.md            the same for reading
"""
import json, re, sys
import yaml
import build_claims as B

HERE = B.HERE


def sentences(raw):
    """Every (line, sentence, keys) with a citation; comments are blanked so that positions hold."""
    t = re.sub(r"(?<!\\)%[^\n]*", lambda m: " " * len(m.group()), raw); found = {}
    for m in re.finditer(r"\\cite\w*\*?(?:\[[^\]]*\])*\{([^}]+)\}", t):
        a = max(t.rfind(". ", 0, m.start()) + 2 if ". " in t[:m.start()] else 0, t.rfind("\n", 0, m.start()) + 1)
        ends = [i for i in (t.find(". ", m.end()), t.find("\n", m.end())) if i >= 0]; b = min(ends) if ends else len(t)
        b += t[b:b + 1] == "."
        ks = found.setdefault((a, b), [])
        ks += [k for k in (x.strip() for x in m.group(1).split(",")) if k not in ks]
    return [(raw[:a].count("\n") + 1, raw[a:b], a, b, ks) for (a, b), ks in sorted(found.items())]


def build():
    raw = (B.ROOT / B.MAIN).read_text(); src = B.pinned(B.MAIN); S = {}
    for f in ("sources.yaml", "background.yaml"):
        d = yaml.safe_load((HERE / f).read_text()); assert not set(S) & set(d), set(S) & set(d); S.update(d)
    L = sentences(raw); cited = {k for *_, ks in L for k in ks}
    if cited != set(S): sys.exit(f"cited without an entry: {sorted(cited - set(S))}; entry without a citation: {sorted(set(S) - cited)}")
    yamls = b"".join((HERE / f).read_bytes() for f in ("sources.yaml", "background.yaml")); plan = "plan:citations"
    g = [{"@id": plan, "@type": "prov:Plan", "name": "Citations of the paper, each with a passage of the cited work", "agent": B.AGENT,
          "prompt_digest": B.sha(yamls), "schema_digest": B.sha((B.PKG / "schema.json").read_bytes())}]
    checked = 0
    for k, s in S.items():
        e = {"@id": "evi:src." + k, "@type": "prov:Entity", "plan": plan, "agent": B.AGENT}
        if "quote" in s:
            checked += B.check_source(k, s)
            e.update(how="quote", summary=s["via"], source={"uri": s["uri"], "sha256": s["sha256"]},
                     target={"hasSource": s["uri"], "selector": {"@type": "oa:TextQuoteSelector", "exact": s["quote"]}})
        else:
            c = f"Candidate passage, not yet compared with the file at {s['uri']}: \"{s['candidate']}\". " if "candidate" in s else "Passage still to be quoted. "
            e.update(how="unknown", summary=c + "Needed: " + s["needs"])
        g.append(e)
    for n, (line, text, a, b, ks) in enumerate(L, 1):
        g.append({"@id": f"evi:text.{n}", "@type": "prov:Entity", "plan": plan, "how": "quote", "agent": B.AGENT, "source": src, "target": {"hasSource": src["uri"],
                  "selector": {"@type": "oa:TextQuoteSelector", "exact": text, "prefix": raw[max(0, a - 40):a], "suffix": raw[b:b + 40]}}})
        for k in ks:
            g.append({"@id": f"act:cite.{n}.{k}", "@type": "prov:Activity", "plan": plan, "kind": "derivation", "performed_by": B.AGENT,
                      "used": [f"evi:text.{n}", "evi:src." + k], "generated": [f"cite:{n}.{k}"]})
            g.append({"@id": f"cite:{n}.{k}", "@type": "prov:Entity", "plan": plan, "how": "derived", "agent": B.AGENT, "summary": f"Citation of {k}, line {line}.",
                      "rationale": "Joins the citing sentence to the passage of the cited work." + (f" Not reached by the quote: {S[k]['leaves']}" if "leaves" in S[k] else "")})
    G = {"@context": json.loads((B.PKG / "context.jsonld").read_text())["@context"], "@graph": g}
    p = HERE / ".tmp.jsonld"; p.write_text(json.dumps(G))
    try: B.pygrits.validate(B.pygrits.load(p))
    finally: p.unlink()
    return L, S, G, checked, src


def state(s): return "quoted" if "quote" in s else "to confirm" if "candidate" in s else "open"


def readable(L, S, src):
    n = {x: sum(state(s) == x for s in S.values()) for x in ("quoted", "to confirm", "open")}
    out = ["# Citations of the paper", "", "Written by `build_citations.py`; do not edit. One row per cited work, then every citing sentence "
           f"([`main.tex` at the quoted version]({src['uri']})).", "", f"{len(S)} works: {n['quoted']} quoted, {n['to confirm']} with a passage to confirm, {n['open']} open.", ""]
    for x in ("quoted", "to confirm", "open"):
        out += [f"## {x.capitalize()}", "", "| Work | What it has to say | Passage | Lines |", "|---|---|---|---|"]
        for k in sorted(k for k in S if state(S[k]) == x):
            s = S[k]; q = s.get("quote") or s.get("candidate")
            out.append(f"| {k} | {s['needs']} | " + (f"\"{q}\" ([source]({s['uri']}))" if q else "") + (f" Not reached: {s['leaves']}" if "leaves" in s else "")
                       + f" | {', '.join(str(l) for l, *_, ks in L if k in ks)} |")
        out.append("")
    out += ["## Citing sentences", ""]
    for line, text, a, b, ks in L: out += [f"Line {line}: {', '.join(f'{k} ({state(S[k])})' for k in ks)}", "", "```latex", text, "```", ""]
    return "\n".join(out)


if __name__ == "__main__":
    L, S, G, checked, src = build()
    files = {"citations.grits.jsonld": json.dumps(G, indent=1, ensure_ascii=False) + "\n", "CITATIONS.md": readable(L, S, src)}
    if "--check" in sys.argv:
        old = [f for f, s in files.items() if not (HERE / f).exists() or (HERE / f).read_text() != s]
        if old: sys.exit("out of date, build again: " + ", ".join(old))
    else:
        for f, s in files.items(): (HERE / f).write_text(s)
    n = [state(s) for s in S.values()]
    print(f"{sum(len(ks) for *_, ks in L)} citations in {len(L)} sentences; {len(S)} works: {n.count('quoted')} quoted ({checked} checked against a local copy), {n.count('to confirm')} to confirm, {n.count('open')} open")
