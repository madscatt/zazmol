## SASSIE and SASmol repositories

Use the current GitHub names and checkout paths for new work.

- SASSIE (formerly `zazzie`) lives in `madscatt/sassie` at `~/git_working_copies/sassie`.
- SASmol (formerly `zazmol`) lives in `madscatt/sasmol` at `~/git_working_copies/sasmol`.

Both projects develop on `dev`. Check `git remote -v` in older checkouts.
The former directory names have no forwarding links. Keep paths in past
run records intact. Existing access restrictions still apply.

## Scientific Computing Guidance

- Do not introduce shortcuts, parameter reductions, approximations, or workflow simplifications solely to save time. Preserve the requested physics, parameter space, and analysis unless explicitly directed otherwise.

- When a shortcut or optimization is possible, propose it separately and explain the expected impact. Do not apply it without approval.

- Prefer correctness, reproducibility, and scientific validity over runtime reduction.

- For long-running jobs, implement a periodic heartbeat ("pulse") indicating the process is still active. Include elapsed time and useful progress metrics when available.

- Clearly identify all assumptions. Never silently replace requested behavior with a simpler alternative.

- Algorithmic and computational improvements are encouraged, but should be presented as recommendations for review before adoption.

## Installed Version Tracking

Installed versions come from build receipts carried with verified artifacts,
not from the current checkout HEAD. Preserve independent release identities;
unknown installations stay unrecorded and partial differing builds stay mixed.
Git hooks must not publish installed revisions. Read `README.md` and the
paired application/framework policies before changing this boundary. Deployment
and live legacy-hook cleanup require their own task scope; local build checks
do not establish deployed acceptance.

Normal supported installs update a configured instance automatically after
owner verification. The one-time binding belongs to the selected Python
environment at `etc/sassie/version-stack.json`; standalone environments need
no website. Preserve the existing verified web-deployment publisher. An update
failure must fail the command and identify the completed install separately.
The binding schema and operator workflow are owned by
`genapp_zazzie/docs/source_revision_metadata.md` in the paired checkout.
Live binding setup and deployment require their own approved scope.

## Scientific Communication

Speak to me as a fellow scientist who uses software to do research. Use
natural, matter-of-fact language and familiar words. Assume scientific
expertise, but explain software engineering terms when necessary. Discuss
scientific methods and results in the language of the science. Do not recast
them as software engineering concepts, objects, or metaphors. Give the answer
first, then the reasoning needed to assess it. Use one consistent name for
each thing; avoid repeatedly renaming or restating the same idea. When
reporting software work, explain what changed, why it matters, and whether it
worked. Keep technical depth when it helps; keep the language plain. Be
personable without flattery or canned enthusiasm.
