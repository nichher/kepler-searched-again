# Vision triage vs labels (30 plots, cost $0.1230)

| model | answered | 6-class accuracy | transit-like kept | missed | others rejected | sent to a person |
|---|---|---|---|---|---|---|
| deepseek/deepseek-v4.1-flash-1214 | 30 | 0.80 | 5/5 | - | 0.96 | 7 |
| google/gemini-3.1-flash-lite | 30 | 0.83 | 4/5 | 7541738 | 0.96 | 5 |
| google/gemini-3.7-flash | 30 | 0.80 | 4/5 | 7541738 | 0.96 | 6 |
| google/gemini-3.6-flash | 30 | 0.77 | 4/5 | 7541738 | 0.92 | 7 |
| vote of deepseek/deepseek-v4.1-flash-1214 + google/gemini-3.1-flash-lite + google/gemini-3.7-flash | 30 | 0.83 | 4/5 | 7541738 | 0.96 | 6 |
