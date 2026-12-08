# Segment Reserve

Inspect which movement tokens a fixed budget retains on each physical axis. This independent research application follows Bio-PM’s released extractor, compares its axis-prefix cap with temporal controls and a standard interval-cover minimax selection, and exports complete saved cases.

The sealed domain has1,536 authored contexts from256 three-axis windows and six input-column permutations. Of480 overbudgetcontexts, minimax improves worst same-axis midpoint coverage radius versus temporal quantiles in 477, ties 3 and worsens 0. No activity classifier, pretrained checkpoint or clinical assessment is executed. Better geometric coverage does not establish better task performance.

Serve `website` over HTTP. The inspector lets you change policy and column order, inspect a saved native waveform and nearest retained center, play or pause saved-token traversal, and export JSON. The atlas filters and exports contexts to CSV. Read PROTOCOL.md, FINDINGS.md, SOURCES.md, NOTICE.md and QA.md for exact definitions and limits.

For local reproduction, create a virtual environment, install `requirements.lock.txt`, run `python research/check.py`, `python research/controls.py`, `python research/fresh_check.py`, and `python build.py`. The fresh checker executes two bounded native-extractor reruns in temporary directories and preserves original results. It checks all integer endpoints exactly, spline floats within absolute 1e-9 and fresh outputs independently. Each original run took about 94 seconds on the recorded local environment; this is provenance, not a hardware performance comparison.

The vendored MIT-licensed upstream preprocessing file is pinned by SHA256. No acquired papers, full upstream repository, weights or private correspondence are redistributed. Public evidence describes actual checks and their limits; publication proof is separately recorded by the owning project.
