# QTrim: Streaming FASTQ Quality Trimmer with Paired-End Sync

Small sequencing labs often need to quality-trim FASTQ files on a server where installing a bioinformatics stack is inconvenient. QTrim is a core-Perl streaming trimmer that cuts at the first failing quality window, filters by minimum length, and keeps paired-end mates in lockstep so no orphan read survives.

**Stack:** Perl  
**Edition:** Public  
**Maintainer:** Alpha Insiders

## Features
- Sliding-window Phred quality trimming with running-sum O(n) scans
- Phred+33 and Phred+64 offsets with shared paired-end length filtering
- Streaming processors with read, kept, discarded, and base-count stats
- Single-end stdout mode plus paired mode writing explicit mate outputs

## Quick start
```bash
perl qtrim.pl --cutoff 20 --window 4 --minlen 12 sample/r1.fastq   or   perl qtrim.pl --paired --out1 R1.trim.fastq --out2 R2.trim.fastq sample/r1.fastq sample/r2.fastq   (tests: prove t/qtrim.t)
```

## Project layout
- `CHANGELOG.md`
- `LICENSE`
- `README.md`
- `VERSION`
- `docs/DEVLOG.md`
- `lib/QTrim.pm`
- `qtrim.pl`
- `sample/r1.fastq`
- `sample/r2.fastq`
- `t/qtrim.t`

## Versioning
This repository follows a versioned commit timeline: each commit in the history records a concrete milestone, starting from 0.1.0 up to v1.0.0. See `CHANGELOG.md` for the full release timeline.

## License
MIT © 2026 Alpha Insiders
