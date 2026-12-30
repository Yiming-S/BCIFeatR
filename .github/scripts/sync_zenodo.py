"""Update BCIFeatR citations only after Zenodo has published the matching tag."""

import argparse
import datetime
import json
import os
from pathlib import Path
import re
import subprocess
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen


REPO = "https://github.com/Yiming-S/BCIFeatR"
CONCEPT = "10.5281/zenodo.25801326"
# The first archive's versions endpoint lists the entire family, newest first.
VERSIONS = "https://zenodo.org/api/records/25801327/versions?size=25"
ROOT = Path(__file__).resolve().parents[2]


def parse_tag(tag):
    if not re.fullmatch(r"v?[0-9]+(?:\.[0-9]+)+", tag):
        raise ValueError("Expected a numeric R package release tag such as v0.4.1")
    return tag.removeprefix("v")


def package_version(description):
    versions = re.findall(r"^Version:\s*(\S+)$", description, re.MULTILINE)
    if len(versions) != 1:
        raise ValueError("Expected a single Version field in DESCRIPTION")
    return versions[0]


def select_tag(version, published, requested):
    """A delayed job must never move main's citations to an older release."""
    if requested:
        if parse_tag(requested) != version:
            raise ValueError("Release does not match DESCRIPTION on main")
        if requested not in published:
            raise ValueError("Tag has no published GitHub release")
        return requested
    candidates = [tag for tag in published if tag in (version, "v" + version)]
    if len(candidates) > 1:
        raise ValueError("Multiple release tags match DESCRIPTION. Specify the tag.")
    return candidates[0] if candidates else None


def find_record(rows, tag):
    version = parse_tag(tag)
    matches = []
    for row in rows:
        meta = row.get("metadata", {})
        number = str(row.get("id", ""))
        doi = "10.5281/zenodo." + number
        if (row.get("status") == "published" and row.get("conceptdoi") == CONCEPT
                and re.fullmatch("[1-9][0-9]*", number) and doi != CONCEPT
                and row.get("doi") == meta.get("doi") == doi
                and meta.get("resource_type", {}).get("type") == "software"
                and meta.get("version") in (version, "v" + version)
                and any(link.get("identifier") == f"{REPO}/tree/{tag}"
                        and link.get("relation") == "isSupplementTo"
                        for link in meta.get("related_identifiers", []))):
            matches.append(row)
    if len(matches) > 1:
        raise ValueError(f"More than one Zenodo record matches {tag}")
    return matches[0] if matches else None


def fetch_versions():
    request = Request(VERSIONS, headers={
        "User-Agent": f"BCIFeatR-citation-sync/1.0 ({REPO})",
        "Accept": "application/json",
    })
    with urlopen(request, timeout=25) as response:
        return json.load(response)["hits"]["hits"]


def wait_for_record(tag, attempts):
    for attempt in range(attempts):
        delay = min(15 * 2 ** attempt, 60)
        try:
            record = find_record(fetch_versions(), tag)
            if record:
                return record
            reason = "archive not yet published"
        except HTTPError as error:
            if error.code not in (404, 408, 429) and error.code < 500:
                raise
            retry = error.headers.get("Retry-After", "")
            if retry.isdigit():
                delay = max(delay, int(retry))
            reason = str(error)
        except (URLError, TimeoutError, ConnectionError, json.JSONDecodeError) as error:
            reason = str(error)
        if attempt + 1 < attempts:
            print(f"{tag}: {reason}. Checking again in {delay}s.", flush=True)
            time.sleep(delay)
    raise RuntimeError(f"No verified Zenodo archive for {tag}: {reason}. No edits made.")


def replace_once(text, pattern, replacement):
    updated, count = re.subn(pattern, lambda _: replacement, text, flags=re.MULTILINE)
    if count != 1:
        raise ValueError(f"Expected one citation field for {pattern!r}, found {count}")
    return updated


def replace_block(text, citation):
    start, end = "<!-- zenodo-citation -->", "<!-- /zenodo-citation -->"
    if text.count(start) != 1 or text.count(end) != 1:
        raise ValueError("Missing or duplicate Zenodo citation markers")
    return replace_once(text, f"^{start}\n(?s:.*?)\n{end}$", f"{start}\n{citation}\n{end}")


def update_files(root, tag, record):
    version = parse_tag(tag)
    if version != package_version((root / "DESCRIPTION").read_text(encoding="utf-8")):
        raise ValueError("Refusing to update a different R package version")
    if not find_record([record], tag):
        raise ValueError("Record does not match the release")
    date = datetime.date.fromisoformat(record["metadata"]["publication_date"])
    doi = record["doi"]
    url = f"https://doi.org/{doi}"

    files = ("README.md", "pkgdown/index.md", "CITATION.cff", "inst/CITATION")
    original = {name: (root / name).read_text(encoding="utf-8") for name in files}
    updated = original.copy()
    updated["README.md"] = replace_block(original["README.md"], (
        f"If you used BCIFeatR {version}, cite the archived version.\n\n"
        f"> Shen, Y. ({date.year}). *BCIFeatR* (v{version}) [Computer software]. Zenodo.\n"
        f"> [{url}]({url})"
    ))
    updated["pkgdown/index.md"] = replace_block(original["pkgdown/index.md"], (
        f"To cite BCIFeatR {version}, use the Zenodo DOI [{doi}]({url})."
    ))
    for key, value in (("version", version), ("date-released", date.isoformat()), ("doi", doi)):
        updated["CITATION.cff"] = replace_once(
            updated["CITATION.cff"], f"^{key}: .+$", f'{key}: "{value}"')
    for key, value in (("version", version), ("year", date.year), ("doi", doi)):
        updated["inst/CITATION"] = replace_once(
            updated["inst/CITATION"], f"^archive_{key} <- .+$", f'archive_{key} <- "{value}"')

    # Validate all four templates before writing any of them.
    changed = [name for name in files if original[name] != updated[name]]
    for name in changed:
        (root / name).write_text(updated[name], encoding="utf-8")
    return changed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tag", default="")
    parser.add_argument("--published", type=Path, required=True, help="JSON list of GitHub release tags")
    parser.add_argument("--attempts", type=int, default=1, choices=range(1, 31))
    args = parser.parse_args()
    version = package_version((ROOT / "DESCRIPTION").read_text(encoding="utf-8"))
    tag = select_tag(version, json.loads(args.published.read_text()), args.tag)
    if not tag:
        print(f"No published release for BCIFeatR {version}. Nothing to sync.")
        return
    parse_tag(tag)
    tagged = subprocess.check_output(
        ["git", "show", f"refs/tags/{tag}:DESCRIPTION"], cwd=ROOT, text=True)
    if package_version(tagged) != version:
        raise ValueError("Tagged DESCRIPTION does not match the release version")
    record = wait_for_record(tag, args.attempts)
    changed = update_files(ROOT, tag, record)
    print(f"Verified {tag} https://doi.org/{record['doi']}")
    print("Updated " + ", ".join(changed) if changed else "Already synchronized.")
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as output:
            print(f"tag={tag}", file=output)
            print(f"changed={'true' if changed else 'false'}", file=output)


if __name__ == "__main__":
    main()
