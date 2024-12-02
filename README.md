# QTrim: Streaming FASTQ Quality Trimmer with Paired-End Sync

> Small sequencing labs often need to quality-trim FASTQ files on a server where installing a bioinformatics stack is inconvenient. QTrim is a core-Perl streaming trimmer that cuts at the first failing quality window, filters by minimum length, and keeps paired-end mates in lockstep so no orphan read survives.

**Stack:** Perl

**Status:** v0.9.0 development checkpoint (2024-12-02)

## Recent checkpoints
- v0.4.0 (2020-12-23): add streaming single-end processor with min-length filtering
- v0.5.0 (2021-12-13): add single-end qtrim command with quality and length flags
- v0.6.0 (2021-12-21): tighten add single-end FASTQ sample with good and quality-failed reads implementation notes in DEVLOG
- v0.7.0 (2024-11-11): add single-end FASTQ sample with good and quality-failed reads
- v0.8.0 (2024-11-16): document add lockstep paired-end processor discarding orphan mates implementation notes in DEVLOG
- v0.9.0 (2024-12-02): polish add lockstep paired-end processor discarding orphan mates implementation notes in DEVLOG

## Next milestone
- v0.10.0: add lockstep paired-end processor discarding orphan mates
