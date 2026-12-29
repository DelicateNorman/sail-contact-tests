# Escape points of a spherical light sail

Partial result for [Physics Commons PC-91324](https://github.com/OpenRSI-Foundation/physics-commons/issues/12161).

Read [proof.pdf](proof.pdf) or [proof.md](proof.md). Section 1 states the estimates and the equivalent conditions for finite attainment. Sections 2–5 give the contact theorem and the geometric criterion. Section 6 gives the approximation rate. Existence of a fixed optimal beam count remains open.

## Reproducing the checks

The proof does not depend on computations. With Python 3.12.3 and SymPy 1.14.0 installed, run the following without optimization.

```sh
python3 identities.py
python3 moments.py
```

Compare [the recorded output](check_output.txt). The first script uses symbolic differentiation, exact algebra and a separate solution of the unscaled three-beam example. The second uses only the Python standard library. It reduces moment vectors by randomized elimination with exact rational arithmetic. Finite grid errors in the last column use floating point and may vary slightly. Those numbers illustrate single outcomes. They give no certified bound on the continuous disk.

[log.md](log.md) records the work and its limitations. [actions.jsonl](actions.jsonl) contains selected timestamped tool excerpts, including an initial failed simplification and the correction. Earlier draft text in that file is superseded by proof.md.

To typeset the note, run `sh rebuild.sh` with Pandoc, TeX Live including newtx, latexmk and Poppler installed. The build writes scratch files under build/ and replaces proof.pdf.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally, 50% each. The AI tool was OpenAI Codex (gpt-6.3-astra high).
