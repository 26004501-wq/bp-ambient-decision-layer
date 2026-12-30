"""v14 format fix: separate declarations from the double-anonymised report.

JID Innovations Guide for Authors explicitly requires author names/affiliations,
corresponding author, ORCiDs, CRediT, data availability, ethics, COI and
acknowledgments to appear in a separate Author Details document, not in the
scientific report shown to reviewers. v13 placed all of them in the manuscript.
This script moves them and renumbers the remaining sections to the journal's
stated order: Abstract, Introduction, Methods & Description, Results,
Discussion and Potential Applications, References, Tables, Figure Legends,
Supplementary Material.
"""
from pathlib import Path

root = Path(r"D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
man = root / "05_report/methods_manuscript.md"
auth = root / "submissions/JIDInnovations/04_AuthorInfo_PLACEHOLDER.md"
data = root / "submissions/JIDInnovations/07_DataAvailability.md"

t = man.read_text(encoding="utf-8")
marker = "## 5. Data availability statement"
assert t.count(marker) == 1, "declarATIONS marker not found exactly once"
head, tail = t.split(marker, 1)
refmark = "## 11. References"
assert tail.count(refmark) == 1
declarations, rest = tail.split(refmark, 1)
rest = refmark + rest

# --- manuscript body -------------------------------------------------------
old_ethics = ("Because this is a secondary analysis of public data, no new institutional "
              "review was sought; the approving ethics committee and the original consent "
              "or waiver basis for each cohort must be reported by the authors in the "
              "accompanying Author Details document.")
new_ethics = ("All source cohorts were de-identified and previously published; ethics "
              "approval and consent information are provided in the separate Author "
              "Details document.")
assert head.count(old_ethics) == 1
head = head.replace(old_ethics, new_ethics)

for old, new in [
    ("## 11. References", "## 5. References"),
    ("## 12. Tables", "## 6. Tables"),
    ("## 13. Figure legends", "## 7. Figure legends"),
    ("## 14. Supplementary material", "## 8. Supplementary material"),
]:
    assert rest.count(old) == 1, old
    rest = rest.replace(old, new)

rest = rest.replace(
    "see Data availability statement and `06_TableList.md`",
    "see `06_TableList.md` and the data-availability statement in the Author Details document",
)
rest = rest.replace("tables listed in §12", "tables listed in §6")
rest = rest.replace("Figures 1–4", "Figures 1–5")

man.write_text(head.rstrip() + "\n\n---\n\n" + rest.lstrip(), encoding="utf-8")

# --- Author Details: append journal-ready statements ----------------------
a = auth.read_text(encoding="utf-8")
block = ("\n\n---\n\n## Manuscript-ready statements (v14 — moved out of the scientific report)\n\n"
         + declarations.strip()
         + "\n\n**Action required:** replace every bracketed field above, insert the public "
           "code repository URL, name the ethics committees and state the consent/waiver "
           "basis for each source cohort, and confirm the exact generative-AI tools and "
           "stages of use.\n")
if "Manuscript-ready statements (v14" not in a:
    auth.write_text(a.rstrip() + block, encoding="utf-8")

# --- Data availability file: fix stale section pointer --------------------
d = data.read_text(encoding="utf-8")
d = d.replace("script index in manuscript §5",
              "script index in the Author Details Code availability section")
d = d.replace("described in Methods §2.", "described in Methods §2")
data.write_text(d, encoding="utf-8")

print("v14 format restructure applied")
print("manuscript sections:", [ln for ln in man.read_text(encoding="utf-8").splitlines() if ln.startswith("## ")])
