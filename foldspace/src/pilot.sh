cd /home/claude/foldspace
while pgrep -f "run.py (tess 0 14|kep 0 5)" >/dev/null; do sleep 3; done
NP=2 nice -n 19 python3 -I src/run.py tess 20 1000 out/pilot_t.jsonl
NP=2 nice -n 19 python3 -I src/run.py kep 6 1000 out/pilot_k.jsonl
echo "$(date -u +%FT%TZ) pilot run finished" >> progress.md
