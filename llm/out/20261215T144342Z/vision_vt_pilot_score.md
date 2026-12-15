# Vision triage vs labels (30 plots, cost $0.0725)

| model | answered | 6-class accuracy | transit-like kept | missed | others rejected | sent to a person |
|---|---|---|---|---|---|---|
| deepseek/deepseek-v4.1-flash-1214 | 30 | 0.73 | 4/5 | 7541738 | 0.96 | 6 |
| openai/gpt-5.1 | 30 | 0.57 | 3/5 | 10683701 7541738 | 0.92 | 5 |
| gemini:gemini-3.6-flash | 23 | 0.60 | 4/5 | 7541738 | 0.71 | 12 |
| gemini:gemini-3.7-flash | 2 | 0.07 | 1/5 | 10197310 10683701 6342758 7541738 | 0.04 | 29 |
| gemini:gemini-3.8-flash | 0 | 0.00 | 0/5 | 10197310 10284655 10683701 6342758 7541738 | 0.00 | 30 |
| vote of deepseek/deepseek-v4.1-flash-1214 + openai/gpt-5.1 | 30 | 0.70 | 4/5 | 7541738 | 0.92 | 7 |
