> **⚠️ Legacy — this repository is no longer maintained.** The code stays available as it is, with no updates or fixes. Send questions to [nucleomics.bioinformatics@vib.be](mailto:nucleomics.bioinformatics@vib.be).

**NCDemuxMGI_parallel.sh**: a custom script to run the MGI off-device demultiplexer in parallel for 4 Lanes

<hr>

### Remarks

The code developed here applies to 10X data sequenced with paired reads of length 28 and 110 bases respectively.

The sequencing includes two barcodes of 10 bases each located at the end of read-2 (between position 90 and 110)

### Running

The script initializes and takes all necessary variable values from the **run_config.yaml** file (using custom functions sourced in the script). **Please review the run_config.yaml file and edit what needs be before running, this code is not performing any check on the provided values**

The sample to barcode list is provided as a two-column tab-separated text file in which column #1 reports sample labels and column#2 the merged string of barcode#1 and barcode#2 (both provided in Forward orientation).

```
./NCDemuxMGI_parallel.sh -h
# Usage: NCDemuxMGI_parallel.sh ...
#
# script version 1.0_2023-03-01
#
# [optional: -c <path to run_config.yaml (default to run_config.yaml in current folder)>]
# [optional: -l => debug: lists all variables and ends]
# [optional: -h <this help text>]
```

**Note:** A command dry call with the **-l** argument will list all variables from the yaml file and their values and stop

### Requirements

* The script expects the MGI SplitBarcode executable (version 2) to be installed and running on the machine (its path should be edited in run_config.yaml)
* GNU parallel is used to execute 4 jobs, one for each lane

REM: please report any misbehaviour so that I can improve this code.

_SP@NC last edit 2023-03-01_

<hr>

<h4>Please send comments and feedback to <a href="mailto:nucleomics.bioinformatics@vib.be">nucleomics.bioinformatics@vib.be</a></h4>

<hr>

![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)

Licensed under the **GNU General Public License v3.0** — see [`LICENSE`](../LICENSE) for the
full text, and [`NOTICE.md`](../NOTICE.md) for attribution and the relicensing history.
