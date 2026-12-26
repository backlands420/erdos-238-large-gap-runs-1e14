#!/bin/bash
# resume-safe: chunk files already present are skipped
cd ~/w/pg3
exec ./pg3f 10000000000 0 100000 run >> run.log 2>&1
