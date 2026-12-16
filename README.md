# SSVEP BCI speller using EMD

University group project by **Marco Baruffaldi and Elena Jacinto Suárez**, Universitat Politècnica de València (UPV), academic year **2025–2026**.

**Courses:** Neuroingeniería; Procesamiento e interpretación de señales biomédicas.

Design of a hierarchical EEG-based speller and offline evaluation of its four-class SSVEP decision pipeline using **empirical mode decomposition (EMD)**. The proposed interface uses three selection levels to access 27 characters, with back/delete commands. The MATLAB implementation evaluates SSVEP classification and decision-quality metrics on previously recorded OpenBMI EEG.

## Processing pipeline

- Select occipital channels **O1, Oz and O2** and apply spatial mean subtraction and a **3–60 Hz** Butterworth band-pass filter.
- Analyze each **4 s** trial using **1 s windows**, advanced every **0.5 s**.
- Decompose each channel/window into up to **six IMFs** and select the component with the greatest aggregate energy at the target frequencies and harmonics.
- Compute Goertzel energy scores at **12, 8.57, 6.67 and 5.45 Hz**, including the first three harmonic orders, and combine normalized scores with temporal weights.
- Evaluate accuracy, confusion matrices, temporal stability, decision confidence and four-class information transfer rate (**ITR**).
- Compare pre/post-task resting EEG using an alpha-peak estimate (**7–13 Hz**), peak-quality filtering and a composite fatigue index.

All six project helper functions are contained in `elena_def.m`; no additional project-specific function files or third-party toolbox folders are needed by this script.

## Repository contents

```text
elena_def.m       Main MATLAB analysis, including its local helper functions
data/README.md   Required external-input structure
docs/            Original final report and presentation
```

- [Final report (PDF)](docs/Trabajo%20final.pdf)
- [Final presentation (PowerPoint)](docs/Tr%20neuro-procesamiento-final.pptx)

Both coursework documents are preserved unchanged, including their original figures, tables and participant-specific metrics. They document the reported findings; the results have not been independently regenerated for this repository.

## Run

Requirements: **MATLAB**, **Signal Processing Toolbox** (`emd`, `butter`, `filtfilt`, `goertzel`, `hann`) and **Statistics and Machine Learning Toolbox** for the statistical visualization/helpers used by the script.

1. Obtain the appropriate OpenBMI SSVEP input independently and place it in `data/`, following [the input guide](data/README.md).
2. The default file is `data/sess02_subj16_EEG_SSVEP.mat`. Change `matfile` near the top of the script to analyze another session/subject.
3. Open this repository in MATLAB and run:

```matlab
elena_def
```

The script prints accuracy, ITR and resting-state metrics, and displays the diagnostic figures. It uses `EEG_SSVEP_test` from the supplied MAT file. Pre/post resting-state metrics are computed when the corresponding rest fields are present.

## Code provenance and scope

`elena_def.m` was selected from the recovered coursework files because its adaptive IMF selection, decision metrics and fatigue analysis correspond most closely to the final report and slides. It is the best-supported recovered candidate, rather than a certified copy of the exact submitted source.

Only the input-path setup has been adapted for this repository: the original absolute path is replaced with a path relative to the script, with a clear missing-input message. The analysis and its local helper functions are preserved. Earlier experiments remain in the local project archive.

Participant EEG, feature MAT files and other datasets are external inputs and are not included. The repository documents an offline analysis and proposed speller architecture; a live spelling interface was not recovered as part of this main implementation.

Original group materials retain their authorship. No redistribution license is asserted for the original coursework or dataset.
