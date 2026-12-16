#!/bin/bash
# Run one LLM job through OpenRouter (key in OPENROUTER_API_KEY; never printed).
# Usage: llm/run.sh JOB   -> llm/out/JOB.md (+ JOB.usage.json); job settings in llm/jobs/JOB.conf:
#   MODEL (ghm:<publisher/model> = GitHub Models on the workflow token, e.g. ghm:openai/gpt-5; an OpenRouter model id, "free" = best available free model, or "gemini:<model>" = Google Gemini
#   directly with the free-tier key in GEMINI_API_KEY, e.g. gemini:gemini-2.5-flash), PROMPT (file),
#   FILES (paths; "NASA:<path>" = file under third_party/kepler-pipeline/source-code/matlab),
#   MAX_TOKENS, REASONING (low|medium|high, optional), NUMBER_LINES (1 = prefix line numbers)
set -euo pipefail
JOB=$1
source "llm/jobs/$JOB.conf"
mkdir -p llm/out
CANDIDATES=$MODEL
if [ "$MODEL" = free ]; then
  curl -fsSL https://openrouter.ai/api/v1/models | jq -r '.data[] | select(.id | endswith(":free")) | "\(.context_length) \(.id)"' \
    | sort -rn > llm/out/free_models.txt
  echo "free models: $(wc -l < llm/out/free_models.txt)"; head -20 llm/out/free_models.txt
  CANDIDATES=""
  for want in ${FREE_PREFER:-muse nemotron-3-ultra deepseek qwen gemma llama gemini mistral}; do
    m=$(awk '$1 >= 64000 {print $2}' llm/out/free_models.txt | grep -i "$want" | head -1 || true)
    [ -n "$m" ] && case " $CANDIDATES " in *" $m "*) ;; *) CANDIDATES="$CANDIDATES $m";; esac
  done
  [ -n "$CANDIDATES" ] || CANDIDATES=$(head -1 llm/out/free_models.txt | cut -d' ' -f2)
  CANDIDATES=$(echo $CANDIDATES | cut -d' ' -f1-3)   # at most three free models, in order of preference
fi
echo "job $JOB: model(s) $CANDIDATES"
body=llm/out/$JOB.input.txt
# a line {{COMMON}} in the prompt is replaced by llm/prompts/_review_common.md
awk '/^\{\{COMMON\}\}$/ { while ((getline l < "llm/prompts/_review_common.md") > 0) print l; next } { print }' "$PROMPT" > "$body"
for f in $FILES; do
  path=$f
  [[ $f == NASA:* ]] && path=third_party/kepler-pipeline/source-code/matlab/${f#NASA:}
  [ -f "$path" ] || { echo "missing $path"; exit 1; }
  printf '\n\n===== FILE: %s (%d lines) =====\n' "${f#NASA:}" "$(wc -l < "$path")" >> "$body"
  if [ "${NUMBER_LINES:-0}" = 1 ]; then cat -n "$path" >> "$body"; else cat "$path" >> "$body"; fi
done
echo "prompt: $(wc -c < "$body") bytes"
ok=0
if [[ $MODEL == gemini:* ]]; then
  GM=${MODEL#gemini:}
  req=$(jq -n --rawfile u "$body" --argjson mt "${MAX_TOKENS:-8000}" \
    '{contents: [{parts: [{text: $u}]}], generationConfig: {maxOutputTokens: $mt, temperature: 0.2}}')
  printf '%s' "$req" > "llm/out/$JOB.request.json"
  for attempt in 1 2 3 4; do   # free tier: back off on 429 / 503
    resp=$(curl -sS -m 900 "https://generativelanguage.googleapis.com/v1beta/models/$GM:generateContent" \
      -H "x-goog-api-key: $GEMINI_API_KEY" -H 'Content-Type: application/json' --data-binary "@llm/out/$JOB.request.json") || resp='{}'
    echo "$resp" | jq -e '[.candidates[0].content.parts[]? | select(.thought | not) | .text] | join("") | length > 0' >/dev/null 2>&1 && { ok=1; break; }
    echo "$MODEL attempt $attempt failed: $(echo "$resp" | jq -c '(.error.status // .candidates[0].finishReason // .)' | head -c 300)"; sleep $((30 * attempt))
  done
  rm -f "llm/out/$JOB.request.json"
  echo "model used: $MODEL (ok=$ok)"
  echo "$resp" | jq -r '[.candidates[0].content.parts[]? | select(.thought | not) | .text] | join("")' > "llm/out/$JOB.md"
  echo "$resp" | jq --arg m "$MODEL" '{model: $m, usage: .usageMetadata}' > "llm/out/$JOB.usage.json"
  cat "llm/out/$JOB.usage.json"
  [ -s "llm/out/$JOB.md" ]; exit
fi
if [[ $MODEL == ghm:* ]]; then   # GitHub Models (Nick's GitHub/Copilot entitlement), workflow token, no API key
  GM=${MODEL#ghm:}
  for mtk in max_completion_tokens max_tokens; do   # newer OpenAI models take max_completion_tokens
    req=$(jq -n --arg m "$GM" --rawfile u "$body" --argjson mt "${MAX_TOKENS:-8000}" --arg k "$mtk" --arg r "${REASONING:-}" \
      '{model: $m, messages: [{role: "user", content: $u}]} + {($k): $mt} + (if $r != "" then {reasoning_effort: $r} else {} end)')
    printf '%s' "$req" > "llm/out/$JOB.request.json"
    for attempt in 1 2 3; do
      resp=$(curl -sS -m 900 https://models.github.ai/inference/chat/completions -H "Authorization: Bearer $GH_MODELS_TOKEN" \
        -H 'Accept: application/vnd.github+json' -H 'X-GitHub-Api-Version: 2022-11-28' -H 'Content-Type: application/json' \
        --data-binary "@llm/out/$JOB.request.json") || resp='{}'
      echo "$resp" | jq -e '.choices[0].message.content | length > 0' >/dev/null 2>&1 && { ok=1; break 2; }
      echo "$MODEL ($mtk) attempt $attempt failed: $(echo "$resp" | jq -c '(.error // .choices[0].finish_reason // .)' 2>/dev/null | head -c 300)"
      echo "$resp" | grep -qiE 'unsupported|unrecognized|not supported|max_tokens|max_completion_tokens|reasoning_effort' && break
      sleep $((30 * attempt))
    done
  done
  rm -f "llm/out/$JOB.request.json"
  echo "model used: $MODEL (ok=$ok)"
  echo "$resp" | jq -r '.choices[0].message.content' > "llm/out/$JOB.md"
  echo "$resp" | jq --arg m "$MODEL" '{model: $m, usage}' > "llm/out/$JOB.usage.json"
  cat "llm/out/$JOB.usage.json"
  [ -s "llm/out/$JOB.md" ] && [ "$(head -c 4 "llm/out/$JOB.md")" != null ]; exit
fi
for MODEL in $CANDIDATES; do
  req=$(jq -n --arg m "$MODEL" --rawfile u "$body" --argjson mt "${MAX_TOKENS:-8000}" --arg r "${REASONING:-}" \
    '{model: $m, messages: [{role: "user", content: $u}], max_tokens: $mt, usage: {include: true}}
     + (if $r != "" then {reasoning: {effort: $r}} else {} end)')
  for attempt in 1 2; do
    printf '%s' "$req" > "llm/out/$JOB.request.json"   # from a file: one argument may not exceed 128 kB
    resp=$(curl -sS -m 900 https://openrouter.ai/api/v1/chat/completions -H "Authorization: Bearer $OPENROUTER_API_KEY" \
      -H 'Content-Type: application/json' -H 'X-Title: kepler-tps-rewrite' --data-binary "@llm/out/$JOB.request.json") || resp='{}'
    echo "$resp" | jq -e '.choices[0].message.content | length > 0' >/dev/null 2>&1 && { ok=1; break 2; }
    echo "$MODEL attempt $attempt failed: $(echo "$resp" | jq -c '(.error // .choices[0].finish_reason // .)' | head -c 300)"; sleep 20
  done
done
rm -f "llm/out/$JOB.request.json"
echo "model used: $MODEL (ok=$ok)"
echo "$resp" | jq -r '.choices[0].message.content' > "llm/out/$JOB.md"
echo "$resp" | jq '{model, usage}' > "llm/out/$JOB.usage.json"
cat "llm/out/$JOB.usage.json"
[ -s "llm/out/$JOB.md" ] && [ "$(head -c 4 "llm/out/$JOB.md")" != null ]
