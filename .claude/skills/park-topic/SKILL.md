---
name: park-topic
description: Park a discussion or idea the user wants to come back to later. Saves the goal, conclusions, evidence and next steps into a research file, a PLAN row and a memory note, then stops working on it. Also resumes a parked topic. Use when the user says "park this", "park it aside", "we will come back to it later", "/park-topic", or "resume <parked topic>".
---

# /park-topic

The user often opens a side topic, for example the YOLO control/telemetry classifier that is now in
`research/drone_transmitters/24_telemetry_detection_PARKED.md`. Parking it means two things. The thinking
must survive a context reset. And the topic must not leak into the current work.

Arguments: `$ARGUMENTS`. This is empty or a topic name to park. `resume <topic>` resumes a topic, and
`list` lists the parked topics.

## Park

1. **Find what to park.** It is the side discussion just held, or the topic named in the arguments.
   Separate it from the main work:
   - what belongs to the parked topic;
   - what was already done as part of the main work. Name this "done", never "parked".

   If the boundary is unclear, ask one question before writing.

2. **Choose the research folder**, by subject:
   - drone links (video, RC, telemetry, Remote ID): `research/drone_transmitters/`. Its tracker is `PLAN.md`.
   - signals the library lacks (satellite, GNSS, short range, aviation, radar, jammers, VHF): `research/signal_gaps/`.
     Its tracker is `PLAN.md`.
   - satellite phones: `research/satcom/`.
   - anything else (tooling, ML, signal-vault, workflow): `research/parked/`. Create it if needed.

   In a numbered folder, use the next free number: `NN_<slug>_PARKED.md`. Elsewhere, use `<YYYY-MM-DD>_<slug>_PARKED.md`.
   If a file on the topic already exists, add a dated section to it instead of making a new file.

3. **Write the file** in plain language, explaining simply first. Use these sections:
   - `# NN — <Title> (PARKED <YYYY-MM-DD>)`, then a `Status:` line saying what is parked and what (if anything) is done.
   - `## The user's goal`: their words, lightly cleaned up, including the purpose behind the request.
   - `## Conclusions so far`: numbered, each with its reason.
   - `## Evidence`:
     - measured numbers with their data paths, scripts and counts;
     - bench data under `bench/<topic>/data/`.

     Mark each item **measured**, **from a source** (cite it) or **proposed / unverified**. Never present a guess as a finding.
   - `## Open questions`.
   - `## Proposed next steps`: the order of work, the entry point (function or tool) and the data still needed.
   - `## How to resume`: the files to read first, and the rules that apply:
     - bench → Python → C++;
     - parity;
     - testdata;
     - ask before running the regression.

   Copy exact numbers and paths from the conversation. Read back files and data rather than paraphrasing from memory.

4. **Track it.**
   - In the folder's `PLAN.md`, add a row to the research-files table: `` `NN_<slug>_PARKED.md` | **PARKED** <date>: <one line> ``.
   - If it is a work item, also add it to "To research before adding" with the reason "parked by the user <date>".
   - `research/parked/` has no PLAN. The file is enough there.

5. **Memory.** Write `<slug>-parked.md` in the project memory directory:
   - `type: project`;
   - a description starting with `PARKED <YYYY-MM-DD> —`;
   - a body with:
     - the goal in 2–3 lines and the main conclusion;
     - the path of the research file;
     - **Why:** the user wants to resume from these findings, not redo them;
     - **How to apply:** do not implement its items until the user resumes it;
     - `[[links]]` to related memories.

   Add the line `- [<Title> (PARKED)](<slug>-parked.md) — <hook>; resume from <file>` to `MEMORY.md`.

6. **Stop.** Do not change code for the parked topic. Do not run tests, regression or data jobs for it.

7. **Report** in 3–4 lines: what was parked, the file path, and what (if anything) was marked done.
   Then go back to the work that was in progress before the side topic. Say in one line what that work is.

## Resume (`/park-topic resume <topic>`)
1. Find the topic in the memory notes whose description starts with `PARKED`, then read its research file in full.
2. Give the user a short summary:
   - the goal;
   - the conclusions;
   - the proposed next step and the data it needs.

   Ask whether to start with that step.
3. When work starts:
   - rename the file to drop `_PARKED`;
   - change the status line to `RESUMED <date>`;
   - update the PLAN row and the memory note, and its description and `MEMORY.md` line.

## List (`/park-topic list`)
List the memory notes marked PARKED, one line each: title, date parked, file.

## Rules
- Folder labels and the user's guesses are not evidence. Record them as claims.
- Keep personal details out. Never put the user's email address in any file.
