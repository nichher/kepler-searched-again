# Vision triage vs labels (30 plots, cost $0.0061)

| model | answered | 6-class accuracy | transit-like kept | missed | others rejected | sent to a person |
|---|---|---|---|---|---|---|
| deepseek/deepseek-v4.1-flash-1214 | 30 | 0.73 | 4/5 | 7541738 | 0.96 | 6 |
| meta/muse-ember-1.1:free | 30 | 0.73 | 4/5 | 7541738 | 0.88 | 8 |
| vote of deepseek/deepseek-v4.1-flash-1214 + meta/muse-ember-1.1:free | 30 | 0.70 | 4/5 | 7541738 | 0.88 | 8 |
