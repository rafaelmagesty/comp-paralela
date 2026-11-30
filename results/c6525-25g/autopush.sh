#!/usr/bin/env bash
# Commita e envia results/c6525-25g a cada 10 min ate a suite terminar.
cd "$(dirname "$0")/../.."
R=results/c6525-25g
push() {
  git add -A $R
  git diff --cached --quiet && return
  git commit -q -m "results(c6525-25g): parcial $(date +%H:%M)

Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>"
  git push -q origin results/c6525-25g && echo "[$(date +%H:%M)] push ok" || echo "[$(date +%H:%M)] push FALHOU"
}
while ! grep -q "REST DONE" $R/rest.log 2>/dev/null; do push; sleep 600; done
push; echo "[$(date +%H:%M)] fim"
