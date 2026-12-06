# Data sources

The CSV files contain analysis inputs and supporting derived quantities. Published results are attributed at row level where applicable. Consult the cited publications for their original observations, replication details, figures and publication terms. The availability of this repository does not confer a license to third-party publications or datasets.

## Field comparisons and trial settings

`treatment_menus.csv` reports dimensionless effect `eta` against the stated `control`. The source is given by `doi` and `source_anchor`. For Meng et al., E5 is the reduction in cumulative near-surface sediment capture against the reported unrestored reference. The three positions were measured within one plant. The Wang et al. PV comparisons concern bed-change targets at specific locations. Menus with a positive reference and a nonnegative target enter the stopping analysis. Several source figures provide published means rather than individual replicates.

`kubuqi_abstract.csv` preserves the candidate names and efficiencies available in the [online abstract](https://doi.org/10.16843/j.sswc.2026342). Blank cells are unknown. The reference was adjacent bare sand. Treatment-specific uncertainty and exact site independence cannot be inferred from the abstract. The numerical bound uses the three reported means and a maximum possible efficiency of one.

`muus_bed_change.csv` contains signed changes in bed elevation (mm), reading bounds and reconstructed material requirements from [Yuan et al.](https://doi.org/10.7522/j.issn.1000-694X.2015.00200), Figs. 9–10. The scour and deposition zones occupy 18 and 108 m². The scores weight by area. The bounds reflect numerical reading uncertainty. There is one study plot per layout.

| Study | Design support |
| --- | --- |
| [Meng et al., Duguitala PV field trial](https://doi.org/10.3390/pr14142332) | PV field sediment capture, Fig. 11 |
| [Wang et al., PV field surface treatments](https://doi.org/10.1002/ldr.3839) | PV field surface change, with row-level figure references |
| [Liu et al., Minqin barrier layouts](https://doi.org/10.1016/j.aeolia.2019.100546) | Fig. 1–2, shared layout with several sampling distances. Synchronization of field runs is unresolved |
| [Qiu et al., straw cover](https://doi.org/10.13870/j.cnki.stbcxb.2020.04.020) | Section 1.4 and Figs. 1, 4, soil loss and downstream size-resolved particle measurements |
| [Wang et al., checkerboard barriers](https://doi.org/10.1016/j.aeolia.2020.100575) | Section 2.2 and Table 5, barrier treatments and reference conditions |
| [Xu et al., wind tunnel particulate matter](https://doi.org/10.3390/agriculture16101034) | Methods and Fig. 5b, simultaneous particulate channels |
| [Zhou et al., consolidated sand blocks](https://doi.org/10.3390/atmos15050571) | Section 2.2, Figs. 3, 6–7 and Appendix A, vertical channels and integrated sand transport |

`resource/catalog.csv` defines the study conditions and which channels are eligible at each treatment. The identifiers `physical_arm_id`, `measurement_bundle_id` and `shared_control_id` refer to design settings, grouped outcomes and the applicable reference. The labels store dimensionless residuals `treated / reference` and reading bounds. These bounds reflect the published reporting precision or available ranges. They do not represent sampling confidence intervals. The endpoint IDs are `E1` for horizontal sediment transport, `E2` for surface loss or signed bed change, and `E4` for downwind particle concentration. Suffixes identify distance, height or size fraction. Signed bed-change channels have an open lower bound before measurement. The resource limits use cover percentage, installed barrier width or grid count according to the original design.

## Conditional exposure responses

`exposure_unit_responses.csv` contains modeled values of `H_first` and `H_second` for Gonghe, Zhangye and Qaidam over seven spring dust events. The unit is person-hours × µg m⁻³ per kg of net mineral dust export reduction. `onset_hour` is in UTC measured from 00:00 on the event date. The integration starts at the scenario onset and runs for `duration_h`. The spectrum codes cover geometric and aerodynamic size definitions and size-selective inlet response. The main comparison uses `geo10`, geometric diameters at or below 10 µm, and 72 hours of follow-up.

The archived unit responses were calculated using the [NOAA GDAS 1° archive](https://www.ready.noaa.gov/gdas1.php), [NOAA Integrated Surface Database](https://www.ncei.noaa.gov/products/land-based-station/integrated-surface-database) dust reports and the [WorldPop China 2020 population grid](https://hub.worldpop.org/geodata/summary?id=29818). The tables in this repository allow recalculation of the site comparisons from those archived responses. The meteorological archives and population grids are available from their providers.
