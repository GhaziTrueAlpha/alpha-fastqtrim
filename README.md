# QTrim: Streaming FASTQ Quality Trimmer with Paired-End Sync

> Small sequencing labs often need to quality-trim FASTQ files on a server where installing a bioinformatics stack is inconvenient. QTrim is a core-Perl streaming trimmer that cuts at the first failing quality window, filters by minimum length, and keeps paired-end mates in lockstep so no orphan read survives.

**Stack:** Perl

**Status:** v0.19.0 development checkpoint (2026-11-11)

## Recent checkpoints
- v0.14.0 (2026-08-07): add paired CLI outputs help and structured error handling
- v0.15.0 (2026-08-18): tighten optimize trimming to running sums and validate quality parameters implementation notes in DEVLOG
- v0.16.0 (2026-09-16): optimize trimming to running sums and validate quality parameters
- v0.17.0 (2026-10-20): add core trimming and paired processor tests with scalar handles
- v0.18.0 (2026-11-04): handle CRLF FASTQ input negative minlen and paired record mismatch tests
- v0.19.0 (2026-11-11): expand finalize qtrim version flag stdin input and CLI integration test implementation notes in DEVLOG

## Next milestone
- v1.0.0: finalize qtrim version flag stdin input and CLI integration test
