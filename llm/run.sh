#!/bin/bash
# Run one LLM job through OpenRouter (key in OPENROUTER_API_KEY; never printed).
# Usage: llm/run.sh JOB   -> llm/out/JOB.md (+ JOB.usage.json); job settings in llm/jobs/JOB.conf:
#   MODEL (an OpenRouter model id, or "free" = best available free model), PROMPT (file),
#   FILES (paths; "NASA:<path>" = file under third_party/kepler-pipeline/source-code/matlab),
#   MAX_TOKENS, REASONING (low|medium|high, optional), NUMBER_LINES (1 = prefix line numbers)
set -euo pipefail
JOB=$1
source "llm/jobs/$JOB.conf"
mkdir -p llm/out
if [ "$MODEL" = free ]; then
  curl -fsSL https://openrouter.ai/api/v1/models | jq -r '.data[] | select(.id | endswith(":free")) | "\(.context_length) \(.id)"' \
    | sort -rn > llm/out/free_models.txt
  echo "free models: $(wc -l < llm/out/free_models.txt)"; head -20 llm/out/free_models.txt
  MODEL=""
  for want in ${FREE_PREFER:-muse deepseek qwen llama gemini mistral}; do
    MODEL=$(awk '$1 >= 64000 {print $2}' llm/out/free_models.txt | grep -i "$want" | head -1 || true)
    [ -n "$MODEL" ] && break
  done
  [ -n "$MODEL" ] || MODEL=$(head -1 llm/out/free_models.txt | cut -d' ' -f2)
fi
echo "job $JOB: model $MODEL"
body=llm/out/$JOB.input.txt
cat "$PROMPT" > "$body"
for f in $FILES; do
  path=$f
  [[ $f == NASA:* ]] && path=third_party/kepler-pipeline/source-code/matlab/${f#NASA:}
  [ -f "$path" ] || { echo "missing $path"; exit 1; }
  printf '\n\n===== FILE: %s (%d lines) =====\n' "${f#NASA:}" "$(wc -l < "$path")" >> "$body"
  if [ "${NUMBER_LINES:-0}" = 1 ]; then cat -n "$path" >> "$body"; else cat "$path" >> "$body"; fi
done
echo "prompt: $(wc -c < "$body") bytes"
req=$(jq -n --arg m "$MODEL" --rawfile u "$body" --argjson mt "${MAX_TOKENS:-8000}" --arg r "${REASONING:-}" \
  '{model: $m, messages: [{role: "user", content: $u}], max_tokens: $mt, usage: {include: true}}
   + (if $r != "" then {reasoning: {effort: $r}} else {} end)')
for attempt in 1 2 3; do
  resp=$(curl -sS -m 900 https://openrouter.ai/api/v1/chat/completions -H "Authorization: Bearer $OPENROUTER_API_KEY" \
    -H 'Content-Type: application/json' -H 'X-Title: kepler-tps-rewrite' -d "$req") || resp='{}'
  echo "$resp" | jq -e '.choices[0].message.content | length > 0' >/dev/null 2>&1 && break
  echo "attempt $attempt failed: $(echo "$resp" | jq -c '.error // .' | head -c 400)"; sleep 30
done
echo "$resp" | jq -r '.choices[0].message.content' > "llm/out/$JOB.md"
echo "$resp" | jq '{model, usage}' > "llm/out/$JOB.usage.json"
cat "llm/out/$JOB.usage.json"
[ -s "llm/out/$JOB.md" ] && [ "$(head -c 4 "llm/out/$JOB.md")" != null ]
