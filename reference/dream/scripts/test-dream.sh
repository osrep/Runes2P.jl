#!/usr/bin/env bash
# Run DREAM's C++ unit tests, including those of the knock-on operator.
source "$(dirname "$0")/common.sh"
cd "$DREAM_BUILD"
./tests/cxx/dreamtests all
