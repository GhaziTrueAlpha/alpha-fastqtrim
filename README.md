# QTrim: Streaming FASTQ Quality Trimmer with Paired-End Sync

> Small sequencing labs often need to quality-trim FASTQ files on a server where installing a bioinformatics stack is inconvenient. QTrim is a core-Perl streaming trimmer that cuts at the first failing quality window, filters by minimum length, and keeps paired-end mates in lockstep so no orphan read survives.

**Stack:** Perl

**Status:** v0.12.0 development checkpoint (2026-04-01)

## Recent checkpoints
- v0.7.0 (2024-11-11): add single-end FASTQ sample with good and quality-failed reads
- v0.8.0 (2024-11-16): document add lockstep paired-end processor discarding orphan mates implementation notes in DEVLOG
- v0.9.0 (2024-12-02): polish add lockstep paired-end processor discarding orphan mates implementation notes in DEVLOG
- v0.10.0 (2025-05-22): add lockstep paired-end processor discarding orphan mates
- v0.11.0 (2026-03-26): add mate FASTQ sample pairing passing and failing quality reads
- v0.12.0 (2026-04-01): review add paired CLI outputs help and structured error handling implementation notes in DEVLOG

## Next milestone
- v0.14.0: add paired CLI outputs help and structured error handling
