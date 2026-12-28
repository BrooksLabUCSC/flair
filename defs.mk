#
# definitions for Makefiles
#
# include with
#   root = ..
#   include ${root}/defs.mk

.PRECIOUS:
.SECONDARY:

VERSION = 3.0.0+dev
PACKAGE_NAME = flair-brookslab-${VERSION}
PACKAGE_FILE_PREFIX = flair_brookslab-${VERSION}

SHELL = /bin/bash
# passed to the shell of every recipe.  These were set in BASHOPTS, which had no
# effect: BASHOPTS contains shopt names, bash overwrites it at startup, and set -e and
# pipefail are in SHELLOPTS.  So every recipe pipeline reported the last stage's
# status alone, and a failing minimap2, samtools or intron-prospector in a rule that
# pipes into another program was reported only when that program also failed.
.SHELLFLAGS = -beEu -o pipefail -c
MAKEFLAGS += -rRw

POETRY = poetry
PYTHON = python3
FLAKE8 = ${PYTHON} -m flake8
PYTEST = ${PYTHON} -m pytest
