#!/bin/bash
for p in $(pgrep -f "sander -O"); do
  cwd=$(readlink -f /proc/$p/cwd 2>/dev/null)
  echo "$p: $(basename "$cwd")"
done
