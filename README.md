# QTrim: Streaming FASTQ Quality Trimmer with Paired-End Sync

> Small sequencing labs often need to quality-trim FASTQ files on a server where installing a bioinformatics stack is inconvenient. QTrim is a core-Perl streaming trimmer that cuts at the first failing quality window, filters by minimum length, and keeps paired-end mates in lockstep so no orphan read survives.

**Stack:** Perl

**Status:** v0.2.0 development checkpoint (2020-02-05)

## Recent checkpoints
- v0.1.0 (2020-01-25): bootstrap sliding-window quality trimmer for single reads
- v0.2.0 (2020-02-05): review add FASTQ record reader with header plus and length checks implementation notes in DEVLOG

## Next milestone
- v0.3.0: add FASTQ record reader with header plus and length checks
