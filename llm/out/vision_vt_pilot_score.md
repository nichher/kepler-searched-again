# Vision triage vs labels (30 plots, cost $0.0176)

| model | answered | 6-class accuracy | transit-like kept | missed | others rejected | sent to a person |
|---|---|---|---|---|---|---|
| deepseek/deepseek-v4.1-flash-1214 | 30 | 0.77 | 4/5 | 7541738 | 0.96 | 6 |
| ~deepseek/deepseek-flash-latest | 30 | 0.77 | 4/5 | 7541738 | 0.96 | 6 |
| meta/muse-ember-1.1:free | 30 | 0.63 | 4/5 | 7541738 | 0.88 | 8 |
| nvidia/nemotron-3.5-super-vl:free | 28 | 0.17 | 3/5 | 10683701 7541738 | 0.58 | 13 |
| nvidia/nemotron-3-nano-omni-30b-a3b-reasoning:free | 9 | 0.10 | 3/5 | 6342758 7541738 | 0.08 | 28 |
| google/gemma-4-26b-a4b-it:free | 3 | 0.10 | 2/5 | 10284655 10683701 7541738 | 0.04 | 29 |
| google/gemma-4-31b-it:free | 1 | 0.00 | 0/5 | 10197310 10284655 10683701 6342758 7541738 | 0.04 | 29 |
| z-ai/glm-5.3-flash:batch | 0 | 0.00 | 0/5 | 10197310 10284655 10683701 6342758 7541738 | 0.00 | 30 |
| vote of deepseek/deepseek-v4.1-flash-1214 + ~deepseek/deepseek-flash-latest + meta/muse-ember-1.1:free | 30 | 0.77 | 4/5 | 7541738 | 0.96 | 6 |
