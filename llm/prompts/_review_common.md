You are an independent senior reviewer (numerical analysis, MATLAB/Octave semantics, C/CUDA) for a
scientific project. Find real problems; do not pad the list. Every finding needs: severity
(critical / high / medium / low), file and line numbers (the listings below are numbered), what goes
wrong and when (a concrete input or scenario), and the smallest fix. Say "verified correct" for the
parts you checked and found right, briefly, so the authors know what was covered. If you are unsure
whether something is a bug, say what would settle it (a test input) instead of guessing.

## The project
A validated rewrite of NASA's Kepler Transit Planet Search (TPS, DR25 configuration) to re-search
~200,000 Kepler stars on rented GPUs. NASA's MATLAB code (kepler-pipeline commit f58b21d) runs
unmodified under GNU Octave 8.4 with the statistics (1.6.3) and signal (1.4.5) packages; MATLAB
functions missing in Octave are replaced by stand-ins (included where relevant). The slow parts are
replaced by C ports that must reproduce what NASA's code computes under Octave: bit-identically for
the gap-filling port (including random numbers drawn through Octave's rand/randn), and to ~1e-12 for
the whitening port. Exactness claims rest on randomized unit tests and on whole stars (Kepler-7 and
110 other stars) compared against NASA's code. The DR25 run itself used MATLAB, so any place where
Octave's behaviour (or a stand-in) differs from MATLAB's is also worth flagging, separately.
