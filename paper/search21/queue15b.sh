#!/bin/sh
# job queue, at most 6 j15c/j15e/j15f processes; jobs: "C" (whole class C with j15e) or "C:S" (class C, root split S
# with j15f, S = child index or none); logs logs/c21_c<C>.log resp. logs/c21_c<C>_<S>.log
cd "$(dirname "$0")"
for job in "$@"; do
  while [ $(ps -eo args | grep -c "^./j15[cef] ") -ge 6 ]; do sleep 60; done
  c=${job%%:*}
  case $job in
    *:*) s=${job#*:}; SPLIT=$s ./j15f $c $((c+1)) 21 6 0 > logs/c21_c${c}_$s.log 2>&1 < /dev/null & ;;
    *) ./j15e $c $((c+1)) 21 6 0 > logs/c21_c$c.log 2>&1 < /dev/null & ;;
  esac
  sleep 3
done
wait
echo ALLDONE > logs/queue_done
