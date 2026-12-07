# Recording the 90-second demo video

A backup for the live demo, and something to link from the pull request. All patients are synthetic.

## Before you record

1. Start the form: ask Claude to start it, or run `python3 iei_app.py` inside the `iei-navigator` folder.
2. In the browser, open http://127.0.0.1:8765, make the window wide, and zoom to 125% (Cmd and +) so text is readable on a projector.
3. Close other tabs and turn on Do Not Disturb so no notifications appear.
4. Press **Cmd + Shift + 5**, choose **Record Selected Portion**, and drag the box over the browser window. Under **Options**, pick your microphone if you want to narrate, or record silently and talk over it live.

## What to click, and what to say

| Time | Click | Say |
|---|---|---|
| 0:00 | (form is open, blank) | “A paediatrician in a district hospital opens IEI Navigator. It runs on this laptop, offline.” |
| 0:08 | **Infant with SCID picture** | “A 5-month-old girl in Nigeria. Thrush, diarrhoea, poor weight gain, a reaction to BCG, a sibling who died in infancy.” |
| 0:20 | Scroll slowly to **Blood results** | “Her lymphocytes are 850 cells per microlitre. The doctor types the number and the unit from the lab slip.” |
| 0:30 | **Get triage report** | |
| 0:33 | Point at the red **URGENT** badge | “Urgent. And the part that can save her life: no more live vaccines, irradiated blood only, refer to immunology now.” |
| 0:40 | Click **WHO_BCG2018** under the first alert | “Every alert links to its source, so anyone can check it.” |
| 0:45 | Scroll to **Next tests** | “Cheapest tests first: repeat blood count and an HIV test, then lymphocyte subsets.” |
| 0:52 | Scroll to **While waiting for results** | “The gene result takes weeks. Meanwhile: take samples before immunoglobulin, isolate, start co-trimoxazole and immunoglobulin, treat the BCG early. Each line has its source; the specialist decides doses.” |
| 1:07 | Scroll to **After the genetic result** (only there if, before 0:30, you fill the form's **Genetic result** row: RAG1, pathogenic, homozygous) | “When the gene result comes back, RAG1 pathogenic and homozygous, the report gives the next steps: genetic diagnosis, refer for transplant, test parents and siblings.” |
| 1:17 | Click **Français**, then **العربية** | “The same report in French and in Arabic.” |
| 1:27 | (stop) | “Every cut-off has a published source. Nothing leaves the computer.” |

Press the stop button in the menu bar. The video is saved on the Desktop as a `.mov` file.

## If the form fails

Before you start, make the five reports in advance (from the skill folder):

```bash
for d in scid msmd antibody hlh fmf; do python3 iei_navigator.py --demo $d --lang fr,ar --output backup/$d; done
```

If the form fails, open `backup/scid/report.html` (or `report.fr.html`) in the browser: the same report, already made.

## Tips

- Do one practice run first; the second take is usually the one to keep.
- Keep it under 90 seconds. Judges watch the first 30 seconds most closely.
- If you narrate, record in a quiet room; otherwise record silently and speak live.
