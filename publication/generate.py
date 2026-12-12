"""Build the three publication assets from the checked-out, reviewed release."""

import argparse
import datetime
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess
import unicodedata
import xml.etree.ElementTree as ET

import yaml

ROOT = Path(__file__).resolve().parents[1]
TEX = "paper_b_moment_inequalities.tex"
PDF = "paper_b_moment_inequalities.pdf"
REPO = "drdedge/centered-polytope-moment-inequalities"
ORCID = "https://orcid.org/0009-0005-9120-0802"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def pandoc(text, *args):
    return subprocess.run(
        ["pandoc", "--wrap=none", "--fail-if-warnings", *args],
        cwd=ROOT, input=text, text=True, stdout=subprocess.PIPE, check=True, timeout=90,
    ).stdout


def format_html(tex):
    # Pandoc omits amsart's abstract and cannot parse nested delimiter sizing.
    src = tex.replace(r"\begin{abstract}", r"\section*{Abstract}")
    src = src.replace(r"\end{abstract}", "").replace(r"\maketitle", "")
    src = re.sub(r"\\[bB]igg?[lr]", "", src)
    rendered = pandoc(src, "-f", "latex", "-t", "html5", "--mathml", "--citeproc",
                      "--bibliography=references.bib", "-M", "link-citations=true")

    # This paper shares a section-local counter across all theorem environments.
    # Equation numbers run continuously, one label per numbered equation.
    labels = re.findall(r"\\label\{([\w:-]+)\}", src)
    require(len(labels) == len(set(labels)), "Duplicate labels")
    numbers = {}
    section = subsection = result = equation = table = 0
    for key in labels:
        if key.startswith("eq:"):
            equation += 1
            numbers[key] = f"({equation})"
            continue
        if key.startswith("tab:"):
            table += 1
            numbers[key] = str(table)
            continue
        if key.startswith("sec:"):
            section += 1
            subsection = result = 0
            numbers[key] = str(section)
        elif key.startswith("subsec:"):
            subsection += 1
            numbers[key] = f"{section}.{subsection}"
        else:
            result += 1
            numbers[key] = f"{section}.{result}"
        if key.startswith(("sec:", "subsec:")):
            pattern = rf'(<h[12] id="{key}">)'
            suffix = ". "
        else:
            pattern = rf'(<div id="{key}" class="\w+">\s*<p><(?:strong|em)>[\w ]+ )\d+'
            suffix = ""
        rendered, count = re.subn(pattern, r"\g<1>" + numbers[key] + suffix, rendered)
        require(count == 1, f"Review numbering for {key}")
    rendered = re.sub(r'(data-reference="([^"]+)">)[^<]+',
                      lambda m: m[1] + numbers[m[2]], rendered)

    def equation_anchors(match):
        keys = re.findall(r"\\label\{([^}]+)\}", match[0])
        return "".join(f'<span id="{key}" class="equation-number">{numbers[key]}</span> '
                       for key in keys) + match[0]

    rendered = re.sub('<math display="block".*?</math>', equation_anchors, rendered, flags=re.S)
    require(table == rendered.count("<caption>") == 1, "Review table numbering")
    rendered = rendered.replace("<caption>", "<caption>Table 1. ")
    rendered = rendered.replace('<div id="refs"', '<h1 id="references">References</h1>\n<div id="refs"')
    rendered = re.sub(r"(</?h)([12])", lambda m: m[1] + str(int(m[2]) + 1), rendered)
    rendered = re.sub(r' style="[^"]*"', "", rendered)
    types = {"roman": "i", "alph": "a", "arabic": "1"}
    enums = re.findall(r"\\begin\{enumerate\}\[label=\(\\(\w+)\*\)\]", tex)
    require(len(enums) == rendered.count("<ol>"), "Review enumerate labels")
    styles = iter(types[key] for key in enums)
    rendered = re.sub("<ol>", lambda m: f'<ol type="{next(styles)}">', rendered)
    return rendered, numbers


def format_markdown(rendered):
    # Protect TeX from the HTML reader, especially inequalities with '<'.
    formulas = []

    def protect(match):
        delim = "$$" if match[1] == "block" else "$"
        expr = html.unescape(re.sub(r"\\label\{[^}]+\}", "", match[2])).strip()
        formulas.append(delim + expr + delim)
        return f"POLYFORMULA{len(formulas)}END"

    body = re.sub(r'<math display="(inline|block)".*?<annotation encoding="application/x-tex">'
                  r'(.*?)</annotation></semantics></math>', protect, rendered, flags=re.S)
    require(len(formulas) == rendered.count("<math "), "Missing math annotation")
    body = re.sub(r' data-reference[^=]*="[^"]+"', "", body)
    body = re.sub(r'<(div|span) [^>]*id="([^"]+)"[^>]*>', r'<a id="\2"></a>', body)
    body = re.sub(r"</?(?:div|span)[^>]*>", "", body)
    md = pandoc(body, "-f", "html", "-t", "markdown-bracketed_spans-fenced_divs")
    for i, formula in enumerate(formulas, 1):
        marker = f"POLYFORMULA{i}END"
        require(md.count(marker) == 1, "Missing or duplicate formula in Markdown")
        md = md.replace(marker, formula)
    return md


def section_text(md, title, notation):
    matches = re.findall(r"^#{2,3} " + re.escape(title) + r" \{[^\n]+\}\n(.+?)(?=^##)", md, re.M | re.S)
    require(len(matches) == 1, f"Missing or duplicate {title}")
    text = re.sub(r"\[([^]]+)\]\(#[^)]+\)", r"\1", matches[0])
    # Unknown formulae must be reviewed before being rendered as plain text.
    text = re.sub(r"\$([^$]+)\$", lambda m: notation[m[1]], text)
    return " ".join(text.replace(chr(96), "").replace("--", "–").split())


def pin_proofs(tex, results, commit, numbers):
    lines = tex.splitlines()
    for item in results:
        key = item.pop("label")
        label = lines.index(r"\label{" + key + "}")
        start = label - 1
        require(start >= 0 and re.match(r"\\begin\{(theorem|corollary|lemma|proposition)\}", lines[start]),
                f"Unrecognized statement for {key}")
        end = lines.index(r"\end{proof}", label)
        block = "\n".join(lines[label:end])
        require(block.count(r"\begin{proof}") == 1 and not re.search(
            r"\\begin\{(theorem|corollary|lemma|proposition)\}", block), f"Ambiguous proof for {key}")
        require(item["name"].split()[1].split("(")[0] == numbers[key], f"Update result number for {key}")
        item["source"] = f"https://github.com/{REPO}/blob/{commit}/{TEX}#L{start+1}-L{end+1}"


def normal(text):
    return re.sub("[^a-z0-9]", "", unicodedata.normalize("NFKC", text).lower())


def generate(tag, pdf, out):
    require(re.fullmatch(r"v\d+\.\d+\.\d+", tag), "Expected a stable tag vX.Y.Z")
    commit = git("rev-parse", "HEAD")
    require(git("rev-parse", f"refs/tags/{tag}^{{commit}}") == commit, "Tag does not match HEAD")
    git("diff", "--quiet", "HEAD", "--", TEX, PDF, "references.bib", "LICENSE", "CITATION.cff",
        ".zenodo.json", "SHA256SUMS.txt", "publication/reviewed.json")
    cff = yaml.safe_load((ROOT / "CITATION.cff").read_text())
    zenodo = json.loads((ROOT / ".zenodo.json").read_text())
    title = cff["title"]
    author, = cff["authors"]
    name = author["given-names"] + " " + author["family-names"]
    date = datetime.date.fromisoformat(str(cff["date-released"]))
    creator, = zenodo["creators"]
    require(name == "David S. Edgeley" and author["affiliation"] == "Independent Researcher"
            and creator["affiliation"] == author["affiliation"]
            and creator["name"] == f"{author['family-names']}, {author['given-names']}"
            and "https://orcid.org/" + creator["orcid"] == ORCID
            and cff["preferred-citation"]["year"] == date.year
            and cff["version"] == tag[1:] and cff["repository-code"] == f"https://github.com/{REPO}"
            and cff["license"] == "CC-BY-4.0" and author["orcid"] == ORCID
            and cff["preferred-citation"]["title"] == title == zenodo["title"]
            and zenodo["license"].lower() == cff["license"].lower()
            and zenodo["publication_type"] == "preprint" and zenodo["access_right"] == "open",
            "Review version, authorship, title or licence metadata")
    files = {"paper.tex": (ROOT / TEX).read_bytes(), "paper.pdf": pdf.read_bytes(),
             "references.bib": (ROOT / "references.bib").read_bytes(),
             "LICENSE.txt": (ROOT / "LICENSE").read_bytes()}
    sums = (ROOT / "SHA256SUMS.txt").read_text().splitlines()
    for key, path in [("paper.pdf", PDF), ("paper.tex", TEX), ("references.bib", "references.bib")]:
        require(digest(files[key]) + "  " + path in sums, f"Checksum mismatch for {path}")
    require(files["paper.pdf"] == (ROOT / PDF).read_bytes(), "PDF differs from the release")
    text = subprocess.check_output(["pdftotext", "-", "-"], input=files["paper.pdf"], timeout=30).decode()
    tex = files["paper.tex"].decode()
    require(normal(title) in normal(tex) and normal(title) in normal(text[:1000])
            and normal(name) in normal(text[:1000]), "PDF identity mismatch")
    record = json.loads((ROOT / "publication/reviewed.json").read_text())
    require(record.pop("manuscript_sha256") == digest(files["paper.tex"]),
            "Manuscript changed. Review publication/reviewed.json before updating its source digest.")
    rendered, numbers = format_html(tex)
    md = format_markdown(rendered)
    notation = record.pop("notation")
    record.update(id="moments", repo=REPO, commit=commit, version=tag, title=title,
                  authors=[name], affiliation=author["affiliation"], license=cff["license"],
                  abstract=section_text(md, "Abstract", notation),
                  ai=section_text(md, "Author Contributions and AI Declaration", notation))
    require(normal(record["abstract"])[:45] in normal(text), "PDF abstract mismatch")
    pin_proofs(tex, record["results"], commit, numbers)
    # The site renders the original abstract above this fragment.
    fragment = rendered[rendered.index('<h2 id="sec:intro">'):]
    root = ET.fromstring("<root>" + fragment + "</root>")
    ids = [n.get("id") for n in root.iter() if n.get("id")]
    require(len(ids) == len(set(ids)) and set(numbers) <= set(ids), "Missing or duplicate anchors")
    anchors = {"#" + key for key in ids}
    require(all(link.get("href", "").startswith("https://") or link.get("href") in anchors
                for link in root.iter("a")), "Unsafe or broken link")
    require(fragment.count('class="proof"') == tex.count(r"\begin{proof}"), "Missing proof")
    files["manuscript.html"] = fragment.encode()
    files["manuscript.md"] = f"""# {title}

{name} · {author['affiliation']} · [ORCID]({ORCID})

[{tag}, {date}](https://github.com/{REPO}/releases/tag/{tag}) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

Converted from the published LaTeX with Pandoc. Citations and layout have been reformatted. Consult the released PDF for the original typesetting.

{md}""".encode()
    packet = {"record": record, "sha256": {key: digest(data) for key, data in files.items()}}
    out.mkdir(parents=True, exist_ok=True)
    for key in ("manuscript.html", "manuscript.md"):
        (out / key).write_bytes(files[key])
    (out / "publication.json").write_text(json.dumps(packet, ensure_ascii=False, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--tag", required=True)
    cli.add_argument("--pdf", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    generate(args.tag, args.pdf, args.out)
