---
tags: hpc gpu ai research-storage-cluster data-privacy
---

# AICR

The Massachusetts AI Compute Resource (AICR) is a multi-institutional GPU cluster for artificial intelligence (AI) research, housed at the Massachusetts Green High Performance Computing Center (MGHPCC). Tufts receives an annual allocation of GPU-hours on AICR, administered by TTS Research Technology (RT), at **no cost** to researchers for GPU time.

AICR is intended for production research **on AI** or research that **makes extensive use of AI**, typically jobs using one to four nodes (8 to 32 GPUs). See the [AICR System Description][aicr-system] for hardware and partitions.

## Who Can Request Access

- Requests must come from a **Tufts University faculty member**. Lab members are added to the faculty member's project.
- All users must have a [Tufts HPC Cluster account](access/10-account-request.md) and demonstrated proficiency on the Tufts HPC Cluster.
- **2BModified**: All users must meet the AICR eligibility requirements in [Requesting Access][aicr-request]. AICR is currently open to initial alpha and beta-test users.

## How to Request

Email tts-research@tufts.edu with the subject `AICR Allocation Request` and include:

- Faculty lead, department, project title, and a brief description of the research
- Tufts usernames (UTLN) of users to add
- GPU type (B200 or RTX PRO 6000) and estimated GPU-hours (GPU count × runtime × number of jobs, and GPU memory needed per job)
- Requested project Work storage size
- A brief description of the data and confirmation that it is permitted under the [AICR Acceptable Use][aicr-aup] policy

RT evaluates requests based on GPU need, fit for AICR, computational readiness, a reasonable usage estimate, and data and security compatibility. Once approved, follow [Getting Started][aicr-getting-started] to log in.

## Storage

- Each user receives Home and Scratch space as described in [AICR Files and Filesystem][aicr-files].

| Storage | Path | Quota | Backup | Purpose |
|---|---|---|---|---|
| Home | `/home/<aicr_username>` | 100 GiB | Snapshots kept for 7 days | Important files and software |
| Scratch | `/scratch/<aicr_username>/` | 10 TiB | No snapshots | Temporary files for running jobs |
| Work | `/work/<aicr_institution>/<aicr_groupname>/` | Varies by project | Snapshots kept for 7 days | Shared project data |

- Each project may request a Work folder. Faculty may apply their Tufts **no-cost Tier 1 storage quota** toward AICR Work storage. The no-cost quota is **10 TB in total** shared between Tufts Tier 1 storage and AICR Work storage; combined storage beyond 10 TB is charged at **$85 per TB per year**.
- Data can be moved between the Tufts HPC Cluster and AICR with Globus; see [Transferring Data on AICR][aicr-transfer].

## Usage Policy

- GPU resources are allocated equally across Tufts research projects and scheduled with **Slurm Fair Share**. RT may redistribute unused capacity or adjust allocations to align with institutional priorities.
- Use must follow the [AICR Acceptable Use][aicr-aup] policy and Tufts policies. **Non-anonymized data** and data requiring security beyond what AICR provides are not permitted.
- AICR requires more user self-support than the Tufts HPC Cluster. See the [AICR User Documentation][aicr-docs] for software, containers, and running jobs.
- Publications using AICR must include the acknowledgment in [Acknowledging AICR][aicr-ack].

> **To Get Support:** - Please email tts-research@tufts.edu for all AICR questions and requests for assistance.

[aicr-ack]: https://docs.aicr.ai/acknowledging-aicr/
[aicr-aup]: https://docs.aicr.ai/acceptable-use/
[aicr-docs]: https://docs.aicr.ai/
[aicr-files]: https://docs.aicr.ai/files/overview/
[aicr-getting-started]: https://docs.aicr.ai/getting-started/
[aicr-request]: https://docs.aicr.ai/request-access/
[aicr-system]: https://docs.aicr.ai/system-description/
[aicr-transfer]: https://docs.aicr.ai/files/transferring-data/
