# Vision triage vs labels (30 plots, cost $0.0198)

| model | answered | 6-class accuracy | transit-like kept | missed | others rejected | sent to a person |
|---|---|---|---|---|---|---|
| deepseek/deepseek-v4.1-flash-1214 | 30 | 0.77 | 5/5 | - | 0.92 | 8 |
| google/gemini-2.5-flash-lite | 30 | 0.43 | 4/5 | 7541738 | 0.54 | 16 |
| google/gemini-3.1-flash-lite-image:batch | 0 | 0.00 | 0/5 | 10197310 10284655 10683701 6342758 7541738 | 0.00 | 30 |
| vote of deepseek/deepseek-v4.1-flash-1214 + google/gemini-2.5-flash-lite | 30 | 0.47 | 5/5 | - | 0.54 | 17 |
