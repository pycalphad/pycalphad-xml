=========
Changelog
=========

0.2.0 (2026-12-15)
==================

* FIX: Round trip the chemical group overrides, the reciprocal parameters with two additional constituents, and the mixing code ``H`` of MQMQA phases in pycalphad 0.12.1. Files are written as version 1, and the MQMQA constituents of version 0 files are read with the element amounts of their DAT files ( :issue:`11` )
* MAINT: Require pycalphad 0.12.1 or later
* MAINT: Support Python 3.14 and 3.15 ( :issue:`12` )

0.1.1 (2022-04-12)
================

* FIX: Fix bug preventing parsing scalar `Expr` as symbolic ( :issue:`4` )


0.1 (2022-03-29)
================

* Initial public release
