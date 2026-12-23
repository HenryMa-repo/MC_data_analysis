# Motion Cloud coding in V1 and MT

**How do neural populations represent the motion across different textures?**

Motion Clouds let us vary **motion direction** and **speed** independently of **texture orientation** and **spatial frequency (SF)**. With simultaneous recordings from V1 and MT, we can test whether motion coding is more invariant to texture in MT than in V1.

## Current MATLAB workflow

| Stage | What the scripts do |
| --- | --- |
| Trial alignment | [Extract stimulus parameters](readstim_info/stiminfo_pertrial.m) from Expo logs and the stimulus index, then [align sorted spikes to stimulus events](data_prepar/seg_and_sorting_check/get_spikt_evt_mrkidx_seg.m). |
| Response preprocessing | [Compute firing rates, d′, and Fano factors](data_prepar/seg_and_sorting_check/unit_statistic_by_condition.m) by condition. Bin spikes for [stimulus responses](data_prepar/preprocess_and_screen/processing_to_count_and_fr.m) and [prestimulus baselines](data_prepar/preprocess_and_screen/processing_to_count_and_fr_baseline.m). |
| Population selection | [Screen units and assemble trials](data_prepar/preprocess_and_screen/data_prepar_with_trialshuffle.m) by area. Shuffle trials within each condition, either by recording group or independently for each neuron. |
| Receptive fields and tuning | [Check receptive field coverage](data_analysis/Unit_RF_stimli_overlay.m), [assess pattern and component selectivity with gratings and plaids](data_analysis/GPL_analysis_by_area.m), and [compare each neuron's preferred speed across SFs](data_analysis/run_preferred_speed_by_sf.m). |
| Static PCA | [Fit PCA separately to condition means and single trials](data_analysis/run_staticPCA.m) in each area. Visualize responses by each of the four stimulus features. |
| Demixed PCA (dPCA) | [Estimate main effects and interactions](data_analysis/run_dPCA.m) for all four features using time-averaged or time-resolved responses. Compare explained variance and visualize population trajectories. |

## Planned analyses

- **Representational geometry** — How much do the subspaces encoding direction, speed, orientation, and SF overlap? Compare subspace dimensions and principal angles in V1 and MT.
- **Neural manifolds** — For each direction and speed, form a point cloud with one mean population response per texture orientation and SF combination. Compare cloud radii, effective dimensions, and separability in V1 and MT. Analyze trial-to-trial variability within each stimulus condition separately.
- **Topology** — Use persistent homology to test whether population responses form a loop as direction varies at a fixed speed and texture. If a loop emerges, does position along it predict direction across textures and speeds?
- **Cross-texture decoding** — Train direction and speed decoders in each area and test them on texture orientations or spatial frequencies held out during training.

*This repository is under active development.*
