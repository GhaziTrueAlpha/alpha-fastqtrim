# QTrim: Streaming FASTQ Quality Trimmer with Paired-End Sync

> Small sequencing labs often need to quality-trim FASTQ files on a server where installing a bioinformatics stack is inconvenient. QTrim is a core-Perl streaming trimmer that cuts at the first failing quality window, filters by minimum length, and keeps paired-end mates in lockstep so no orphan read survives.

**Stack:** Perl

**Status:** v0.15.0 development checkpoint (2026-08-18)

## Recent checkpoints
- v0.10.0 (2025-05-22): add lockstep paired-end processor discarding orphan mates
- v0.11.0 (2026-03-26): add mate FASTQ sample pairing passing and failing quality reads
- v0.12.0 (2026-04-01): review add paired CLI outputs help and structured error handling implementation notes in DEVLOG
- v0.13.0 (2026-04-12): clarify qtrim.pl design notes ahead of v0.14.0
- v0.14.0 (2026-08-07): add paired CLI outputs help and structured error handling
- v0.15.0 (2026-08-18): tighten optimize trimming to running sums and validate quality parameters implementation notes in DEVLOG

## Next milestone
- v0.16.0: optimize trimming to running sums and validate quality parameters
