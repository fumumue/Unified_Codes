#!/bin/bash
# usage: check_fault.sh <修正後.c> <修正前.c>
for tag in new old; do
  src=$([ $tag = new ] && echo "$1" || echo "$2")
  cp "$src" /tmp/uc_$tag.c
  sed -i 's|^  xhat\[n\] = dv\[best\];|  xhat[n] = dv[best]; if (n == 1007) xhat[n] ^= 1; /* TEST FAULT */|' /tmp/uc_$tag.c
  [ "$(grep -c 'TEST FAULT' /tmp/uc_$tag.c)" = 1 ] || { echo "$tag: sed が1行に当たらない"; continue; }
  gcc -O2 -fopenmp -std=gnu11 -o /tmp/uc_$tag /tmp/uc_$tag.c -lm || continue
  echo "== $tag (n=900 を壊す)"
  /tmp/uc_$tag --M 884 --errors 300 -vote 1 | grep -E "wrong|recovered|FAILED"
done
