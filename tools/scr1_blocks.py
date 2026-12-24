"""Season scramble with NASA's DR25 ordering #1 (KSCI-19114-002, section 2.4): Q13-Q16, Q9-Q12, Q5-Q8, Q1-Q4, Q17.
Whole quarters are laid end to end in the new order (they are not forced into the old quarters' slots, as
tools/season_scramble.py does); time stamps stay with the slots.
KR_SCR1_GAPS: which quarter an inter-quarter gap
moves with: after (default, the quarter before the gap) | before."""
import os
import numpy as np
RANGE = {1: (1105, 2743), 2: (2965, 7318), 3: (7404, 11773), 4: (11914, 16310), 5: (16373, 21006), 6: (21069, 25466),
         7: (25509, 29883), 8: (30657, 33935), 9: (34237, 39004), 10: (39049, 43621), 11: (43667, 48420), 12: (48473, 52516),
         13: (52551, 56971), 14: (57024, 61780), 15: (61886, 66665), 16: (66712, 70914), 17: (70976, 72531)}
SHIFT = int(os.environ.get('KR_SCR1_SHIFT', '12'))
ORDER = [13, 14, 15, 16, 9, 10, 11, 12, 5, 6, 7, 8, 1, 2, 3, 4]


def source_index(c_start, n):
    """src[i]: which original cadence position supplies slot i; lab[i]: position (1..17) of its quarter, -1 in gaps."""
    how = os.environ.get('KR_SCR1_GAPS', 'after')
    src = np.arange(n); parts, labs = [], []
    if how == 'fixed':          # quarters packed over the non-gap slots; gap slots stay gaps
        slots = np.concatenate([np.arange(RANGE[q][0], RANGE[q][1] + 1) for q in range(1, 17)]) - c_start
        dat = np.concatenate([np.arange(RANGE[q][0], RANGE[q][1] + 1) for q in ORDER]) - c_start
        src[slots] = dat
        return src
    for q in ORDER:
        a, b = RANGE[q]
        if how == 'after':
            b = RANGE[q + 1][0] - 1
        else:
            a = RANGE[q - 1][1] + 1 if q > 1 else a
        parts.append(np.arange(a, b + 1) - c_start)
    p = np.concatenate(parts)
    if how == 'after':
        # NASA's own SCR1 epochs (166 first signals, coverage >= 0.6) put Q9-Q12 and Q5-Q8 SHIFT cadences later than
        # plain end-to-end laying, Q13-Q16 and Q1-Q4 at 0: SHIFT empty cadences move from behind Q8 to behind Q16.
        k16 = sum(len(x) for x in parts[:4]); k1 = sum(len(x) for x in parts[:12])
        p = np.concatenate([p[:k16], p[k1 - SHIFT:k1], p[k16:k1 - SHIFT], p[k1:]])
    src[RANGE[1][0] - c_start:RANGE[1][0] - c_start + p.size] = p
    return src


def scramble(c_start, qtr, cols):
    src = source_index(c_start, len(qtr))
    q = np.asarray(qtr)[src]
    pos = {o: i + 1 for i, o in enumerate(ORDER)}; pos[17] = 17
    lab = np.array([pos.get(int(x), -1) for x in q])
    return lab, {k: np.asarray(v)[src] for k, v in cols.items()}
