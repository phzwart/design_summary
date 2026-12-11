"""Build pygrits source snaps: one JSON-LD graph per cited source with a PDF in papers/.

Usage: python papers/snaps/build_snaps.py   (needs pygrits and pdftotext)
Each quote is checked to occur verbatim in the text extracted from the PDF.
"""
import hashlib
import json
import pathlib
import re
import subprocess

import pygrits
from pygrits import load, validate

HERE = pathlib.Path(__file__).resolve().parent
PAPERS = HERE.parent
AGENT = "claude-fable-5-2"

# key: (source URI of the copy read, exact quote, [(claim id, claim, where it is made, rationale)])
SNAPS = {
    "torquato2006": (
        "https://arxiv.org/abs/cond-mat/0608402v1",
        "we determine the saturation density, pair correlation function, cumulative coordination number",
        [("claim", "Statistical physics describes the pair correlation of hard-core point patterns.",
          "jsr-paper/main.tex, Introduction",
          "The source reports the pair correlation function of random sequential addition of hard spheres, a hard-core point pattern, in one to six dimensions.")],
    ),
    "torquato2003": (
        "https://arxiv.org/abs/cond-mat/0311532v1",
        "variance in the number of points contained within a regularly-shaped window",
        [("claim", "The variance of the number of points of a pattern inside a window is treated for general point patterns.",
          "report/report.md, source table",
          "The source states this quantity as its object of study.")],
    ),
    "middlemas2020": (
        "https://arxiv.org/abs/2009.00123v2",
        "find that a finite number suffice",
        [("claim", "For stealthy hyperuniform systems a finite number of n-point correlation functions determines the nearest-neighbour functions.",
          "report/report.md, source table",
          "The quoted clause answers the question, posed in the same sentence of the abstract, of how many n-point correlation functions are needed.")],
    ),
    "haupt2011": (
        "https://arxiv.org/abs/1001.5311v2",
        "DS can detect and localize far weaker signals than possible from non-adaptive measurements",
        [("claim-gain", "The gain of sequential refinement over any fixed sample is established for sparse signals in noise.",
          "jsr-paper/main.tex, Introduction",
          "Distilled sensing (DS) is a sequential sampling-and-refinement procedure for sparse signals in Gaussian noise; the quote states its advantage over non-adaptive measurement."),
         ("claim-stages", "Multi-stage refinement is analysed for sparse signals in noise.",
          "jsr-paper/main.tex, Discussion",
          "The source describes DS as multi-stage; it retains a subset of locations at each stage and is not a tree search, which is why the manuscript sentence names multi-stage refinement next to tree searches.")],
    ),
    "davenport2012": (
        "https://arxiv.org/abs/1202.0937v2",
        "show that it improves on what any nonadaptive method can achieve",
        [("claim", "A tree search over a hierarchy is analysed for a sparse signal in noise.",
          "jsr-paper/main.tex, Discussion",
          "The method referred to is a recursive bisection of the search interval, a binary tree search, for one non-zero entry observed in noise.")],
    ),
    "wang2021": (
        "https://arxiv.org/abs/1612.09067v4",
        "The chosen subset conforms to a predetermined tree structure",
        [("claim", "A tree search over a hierarchy is analysed for rare events.",
          "jsr-paper/main.tex, Discussion",
          "The source treats detection of rare anomalous processes with aggregated observations taken on the nodes of a tree.")],
    ),
    "kailkhura2018": (
        "https://arxiv.org/abs/1712.06028v1",
        "strong connection between the proposed space-filling spectral designs and coverage based designs",
        [("claim", "Sample-design studies treat Poisson-disk patterns and their variants as space-filling designs.",
          "jsr-paper/main.tex, Introduction",
          "The sentence continues with Poisson disk sampling as the coverage-based design meant, and the source defines its space-filling designs through a pair correlation function with an empty disc around each point.")],
    ),
    "lisi2021": (
        "https://arxiv.org/abs/2002.02289v1",
        "Our experiments reveal large areas with homogeneous twist angle",
        [("claim", "In photoemission, an area of uniform twist angle lies inside a twisted bilayer inside a stacked device: an instance of nested heterogeneity.",
          "jsr-paper/main.tex, Introduction",
          "The source maps twisted bilayer graphene devices (a van der Waals stack on hBN) with nano-ARPES and reports that the flat band is found in areas of homogeneous twist angle; it also states that open devices have not matched the twist-angle homogeneity of encapsulated ones, so such areas are sub-regions of the bilayer.")],
    ),
}


def norm(t):
    t = t.replace("­", "").replace("ﬁ", "fi").replace("ﬂ", "fl")
    t = re.sub(r"-\s*\n\s*", "-", t)          # keep hyphen at line breaks, then try both forms
    return re.sub(r"\s+", " ", t)


def main():
    sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
    plan_digest = sha(HERE / "PLAN.md")
    schema_digest = sha(pathlib.Path(pygrits.__file__).parent / "schema.json")
    for key, (uri, quote, claims) in SNAPS.items():
        pdf = PAPERS / f"{key}.pdf"
        if not pdf.exists():
            print(f"{key}: no PDF, skipped")
            continue
        text = norm(subprocess.run(["pdftotext", str(pdf), "-"], capture_output=True, text=True).stdout)
        i = text.find(quote)
        if i < 0:
            alt = text.replace("- ", "")
            assert quote in alt, f"{key}: quote not found verbatim"
            text, i = alt, alt.find(quote)
        plan = f"plan:source-snaps"
        graph = [
            {"@id": plan, "@type": "prov:Plan", "name": "source snaps for the manuscript",
             "prompt_digest": plan_digest, "schema_digest": schema_digest, "agent": AGENT},
            {"@id": f"evi:{key}-quote", "@type": "prov:Entity", "plan": plan, "how": "quote", "agent": AGENT,
             "source": {"uri": uri, "sha256": sha(pdf)},
             "target": {"hasSource": uri, "selector": {
                 "@type": "oa:TextQuoteSelector", "exact": quote,
                 "prefix": text[max(0, i - 16):i], "suffix": text[i + len(quote):i + len(quote) + 16]}}},
        ]
        for cid, claim, where, why in claims:
            graph.append({"@id": f"ent:{key}-{cid}", "@type": "prov:Entity", "plan": plan, "how": "derived",
                          "agent": AGENT, "summary": f"{claim} (Stated in {where}.)", "rationale": why})
            graph.append({"@id": f"act:{key}-{cid}-support", "@type": "prov:Activity", "plan": plan,
                          "kind": "support", "performed_by": AGENT,
                          "used": [f"evi:{key}-quote", f"ent:{key}-{cid}"]})
        doc = {"@context": "context.jsonld", "@graph": graph}
        validate(load(doc))
        (HERE / f"{key}.jsonld").write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
        print(f"{key}: ok, {len(quote.split())} words quoted, {len(graph)} nodes")


if __name__ == "__main__":
    main()
