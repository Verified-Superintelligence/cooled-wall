# A unique hot-spot transition in a wall with a circular cooling channel

Devin Liu · Verified Superintelligence, Inc. · 22 December 2026

Read [the preprint](cooled-wall.pdf) for the boundary conditions, proof, references and contributions. The switch is between regional maxima at fixed geometry. The radius-based Biot number at the sole tie lies strictly between 0.4810788067 and 0.4810788070. The center and both edges are the only hottest points at the tie. The result concerns a steady two-dimensional model.

## Verify offline

From the root of the repository, run

~~~sh
cd certificate
python3 -I -S -B run.py
~~~

Use Python 3.9 or later. No additional packages or network access are required. Check for exit status zero and the final success message described in the [certificate guide](certificate/README.md). The programs check finite rational inequalities. The preprint gives the analytic steps, including the one-sided derivative argument.

The repository includes SHA256SUMS. From the directory containing this README, use `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux to detect damaged files.

## Reuse

The paper, documentation and witness.json are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Credit Devin Liu, cite the title and version date, link to the license and indicate changes. The Python files are licensed under the [Apache License, Version 2.0](LICENSE-APACHE-2.0.txt).
