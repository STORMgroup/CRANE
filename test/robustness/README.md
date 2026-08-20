# Perturbation Analysis

In order to evaluate CRANE's robustness, follow these steps:

1. Compile the segmenter and CRANE executable in [../../src/](../../src/)

2. Install the necessary tools by following the steps in [test](../)
   
3. Download then segment and correct the datasets in [../data/crane_datasets/](../data/crane_datasets/)

4. Run perturb_reads.sh to generate all possible perturbations, and create a CRANE-corrected version of each:
   
```bash
bash ./perturb_reads.sh [THREAD_COUNT]
```

5. Then run dtw_all.sh to perform DTW alignment of all perturbed reads to their expected event sequences:
```bash
bash ./dtw_all.sh [THREAD_COUNT]
```

The output will be in dtw_summary.txt, which gives the average distance of reads to their expected event values, with uncorrected/corrected versions for each perturbation.