# Provenance of the ported physics kernels

This note records how `src/physics/abSetupStokes.m`, `src/physics/physStokes.m`
and `src/opt/mmaStep.m` came to be in this repository, and what was searched
before the repository was published. It is a record of a search, not a claim of
independent authorship.

## 1. What was ported, and from where

The constant-property forced-convection solver was ported, not rewritten, from
the author's earlier project in the same line of work (version 1.3.0 of that
project, frozen 2026-09-15). That project had itself been split off from an
earlier version (1.19.0) of the author's codebase. Both earlier generations are
the author's own work; neither is redistributed here.

`docs/port_manifest.tsv` lists every ported file with the SHA-256 of its source,
and `docs/freeze_Thermofluid_2026-09-15.json` records
the hashes of the frozen source tree (80 files, source and results together, so
that the code version behind a stored result stays traceable).

The port was verified numerically rather than by inspection: the port-regression
check compares nodal gradients, pressure drop, its gradient, temperature and
velocity against the frozen source and finds them bit-identical, with the
objective differing by a relative 2.3e-16.

## 2. What changed after the port

One file is not byte-identical to its source. Two changes separate the three
generations, both in `abSetupStokes.m`:

| file | change | recorded in |
|---|---|---|
| `abSetupStokes.m` | opening geometry snapped to element boundaries by physical fraction | source project's CHANGELOG, v0.1.0 |
| `abSetupStokes.m` | Brinkman-aware pressure stabilisation, `tau_e = h^2 / (12 mu + alpha_e h^2)` | this repository, CHANGELOG, v1.1.0 |

`physStokes.m` is byte-identical across all three generations; `mmaStep.m` and
`predictors.m` are byte-identical to the frozen source. Every difference is
therefore accounted for by a CHANGELOG entry — none is an unexplained edit.

## 3. What was searched

The headers and full text of all three generations were searched for:

- `copyright`, `licen[cs]e`, `licence`
- `adapted from`, `based on (the) work`, `based on (the) code`, `courtesy`,
  `copied from`, `ported from`
- the names of widely circulated topology-optimisation codes and their authors
  (`top88`, `andreassen`, `sigmund`, `bendsøe`, `topopt`)
- author names and project names of any kind

The result was negative in all three generations: no copyright line, no author
name, no third-party project name, no licence text. The only references found
are to the *methods*:

- `abSetupStokes.m` and `physStokes.m`: the Brinkman interpolation of
  Borrvall & Petersson (2003);
- `abSetupStokes.m`: Q1/Q1 elements with Brezzi–Pitkainen pressure
  stabilisation (spelling as in the source headers);
- `mmaStep.m`: an own implementation of the method of moving asymptotes
  following Svanberg (1987) — the algorithm is his, the code is not.

## 4. Reading of this record

"No third-party provenance found" is a bounded statement about this search. The
earliest generation that can still be inspected is version 1.19.0; nothing
earlier survives as a separate copy. The statement therefore does not certify
that no similar code exists anywhere — it certifies that nothing in the
inspectable chain carries an attribution, and that every edit is documented.

`docs/port_manifest.tsv` is the machine-checkable half of this: check a source
hash against the frozen tree and the claim above can be re-verified without
reading this note.

## 5. Modelling notes

The element numbering in `abSetupStokes.m` follows the standard Q1 node
numbering used throughout the topology-optimisation literature (the
`nodenrs` / `edofVec` / `nodeMat` layout). This is a conventional formulation,
not code copied from a specific implementation; the assembly, stabilisation and
boundary conditions are specific to this problem.
