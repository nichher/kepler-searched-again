# Three tests on public Vesuvius Challenge scans

The rules were fixed before any result: `RULES_CDE.md` (hash in `RULES_CDE.sha256`).
Later changes, each with what had been seen: `DEVIATIONS_CDE.md`.

- **C** rebuilds a labelled piece of PHerc0500P2 from the raw X-ray pictures with the team's public program (`foundation/vc_tomography`), once with every even and
  once with every odd angle. The difference is noise, the common part is papyrus. `c_run.py`, `c_lib.py`, `sheet.py`
- **D** asks how much ink in Scroll 1 lies away from the written face. **E** looks on the back of the next sheet for a dent or a copy of the ink.
  (code: second run)
- `vm_ct.sh` is the third run: `proof.py` first (the unchanged program against `0005-ct-backprojection.diff`, a faster CPU loop: same bytes? how much faster?), then test C.
  D and E are finished and not repeated here. `geometry_measured.json` is the geometry this program measured on the scan in the second run.

Output holds numbers, averages over at least 30 points per cell and average profiles. No picture, crop, position or transcription of scroll text is written.

## Data credit
Vesuvius Challenge open data, bucket `vesuvius-challenge-open-data`: PHerc0500P2, PHercParis4 (Scroll 1). Licence: CC BY-NC 4.0
(https://creativecommons.org/licenses/by-nc/4.0/). Credit: Vesuvius Challenge / Scroll Prize, ESRF beamline BM18, and the institutions that hold and scanned the papyri. The
averages here are derived from that data and carry the same licence. Scroll 1 material has a publication reserve until 25 June 2027.
The program `vc_tomography` belongs to the ScrollPrize/villa repository and keeps its own licence; `a_lib.py`, `a_run.py`, `zio.py` come from tests A and B.
