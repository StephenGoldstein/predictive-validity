# Predictive Validity in Drug Development

<!-- Rendered by `python -m report` from report/output/*/numbers.json into REPORT.md, the doc's main tab.
     Every number in braces comes from the generated outputs; edit prose here, never the numbers. -->

## Introduction

The number of new drugs approved per billion dollars of R&D spending halved roughly every nine years from 1950 to 2010 ([Scannell et al. 2012](https://doi.org/10.1038/nrd3681)), and has flattened since ([Ringel et al. 2020](https://doi.org/10.1038/d41573-020-00059-3)). Only 7.9% of programs that enter Phase 1 reach FDA approval ([Thomas et al. 2021, BIO](https://go.bio.org/rs/490-EHZ-999/images/ClinicalDevelopmentSuccessRates2011_2020.pdf)), and we can see little of why the rest fail.

Scannell and colleagues called the decline Eroom's Law and blamed, among other causes, an overestimate of how much molecular biology and high-throughput screening raise the chance that a molecule works in patients. [Scannell and Bosley (2016)](https://doi.org/10.1371/journal.pone.0147215) then showed that a model's *predictive validity*, how well its output tracks the clinical outcome, matters far more than its throughput. Some evidence types have been measured: genetic support makes a target–indication pair about 2.6 times as likely to go from Phase 1 to launch ([Minikel et al. 2024](https://doi.org/10.1038/s41586-024-07316-0); [Nelson et al. 2015](https://doi.org/10.1038/ng.3314)), and AstraZeneca's "5Rs" review of its own pipeline raised its success rate from 4% to 19% ([Cook et al. 2014](https://doi.org/10.1038/nrd4309); [Morgan et al. 2018](https://doi.org/10.1038/nrd.2017.244)). Most of the evidence that drug programs rest on has never been scored this way.

This report scores it from primary records. Every interventional drug, biological, genetic or combination-product study on ClinicalTrials.gov (227,130 studies, snapshot of 2026-11-02) was resolved to the molecular entities it tests and the MONDO diseases it treats, and joined to every FDA approval we could document (Drugs@FDA, 6,739 approved uses read from approval letters, labels, and 229 CBER biologics applications). The unit is a *development program*: one molecular entity developed for one indication. Every program that entered a phase in 2008–2019 is counted.

1. **Industry failure modes:** how often programs advance at each phase and why they stop.
2. **Predictive power of preclinical evidence:** which evidence known before a phase predicts approval and Phase 2 success, whether stronger or more specific evidence does better, and where it holds.

Every classification was made by an LLM reading the source record, and the main labels were checked against an independent re-derivation of a seeded sample (Appendix).


## A history of drug development

Over the past century, drug development moved from natural observation and phenotypic screening to target-based and genetically grounded hypotheses. Each era narrowed the unit of the biological hypothesis, from a whole-organism effect to a target in a specific patient context.

![Eras of drug discovery: the technology of each era and the unit of its biological hypothesis](report/output/figures/history.png)

## Industry failure modes

For development programs that entered a phase in 2008–2019 and were developed in the US, the likelihood of FDA approval from Phase 1 is 11.4% (95% CI 10.3%–12.7%), against BIO's 7.9% for 2011–2020 (6.8% for novel drugs). Across all industry programs registered on ClinicalTrials.gov, including those run only outside the US, it is 7.9%. Once each stop is traced to its cause, efficacy or exposure explains 47% of Phase 2 and 3 stops and sponsor decisions 21%.

### How programs are counted

12,752 programs of 7,013 individual drugs entered at least one phase in 2008–2019. Entries end in 2019 so that every program has had at least six years to advance or stop before the snapshot; registration of industry trials became mandatory in the US in late 2007, so the window starts in 2008. A program is one molecular entity developed for one indication; it enters a phase when its first industry trial of that phase starts, and *advances* when a later-phase trial in the disease starts or the FDA approves it for the disease. A program the registry shows as stopped but that tracing found had gone on counts as advancing when a later-phase trial started elsewhere, and as still running when its development went on recently. As in BIO's report, each phase's success rate is advanced ÷ (advanced + stopped), and LOA is their product. The full counting rules are in the appendix.

### Why programs stop

For 2,979 of the 5,486 Phase 2 and 3 stops among 2008–2019 entries, the registry gives no usable reason: none at all, only "sponsor decision", an unspecified "other" reason, a mixed primary endpoint, or an efficacy reason that the reading of efficacy failures below found wrong. An LLM traced each of these through the program's trials and a web search of company releases, filings and news. It found a sourced cause for 73% and a likely cause for 98%. How it works, and how well it does on stops whose reason is known, is in the appendix.

**Some recorded stops were not stops.** Tracing found that 351 Phase 2 and 3 programs the registry shows as stopped had carried on: under another registry, region, name or combination, or through FDA approval for the disease. Another 66 were never development programs: academic studies using an approved drug as a research tool, or drug-interaction and dosing studies. The cause shares in this section leave all of them out, and the success rates above count what tracing found: a later phase as advancing, development still under way as still running, and non-programs not at all. Read from ClinicalTrials.gov alone, counting them all as stops, the likelihood of approval would be 6.9% across all programs rather than 7.9%, and 10.5% for programs developed in the US rather than 11.4%.

**Efficacy is the main reason programs stop in Phases 2 and 3.** Counting sourced and likely causes, efficacy or exposure ended 47% of Phase 2 stops and 47% of Phase 3 stops, against 29% of Phase 2 and 3 stops as the registry records them. Sponsor decisions are the next largest cause in Phase 2 (24%) and the largest in Phase 1 (45%). In Phase 3, 29% of stops followed a positive readout. Safety is rare once only stops whose sponsor gives a safety reason count: 4% in Phase 2 and 4% in Phase 3.

**Why drugs that engaged their target still failed.** Of the efficacy stops whose engagement was examined, 48% are drugs that reached and engaged their target while the disease did not respond (1,148 stops). Each falls in one of three groups, and within it one subcategory, first from what other drugs on the same target went on to do and, where that leaves the question open, from the program's own sources:

* **The target is not causal** (74%, 846 stops): the target goes along with the disease but does not drive it. It is a biomarker, readout or surrogate, or the biology routes around it, as with CETP inhibitors, NK1 antagonists, 11β-HSD1 inhibitors in type 2 diabetes and anti-IL-13 antibodies in asthma. Where a drug on the target worked in a "related" disease, that disease was almost always a different one (asthma for COPD, ankylosing spondylitis for osteoarthritis), not a subgroup or stage of this one. Where a drug on the target had worked in what the ontology counts as the same disease but the program's sources found the target not causal, a comparison of the two usually found a different disease after all (small-cell for non-small-cell lung cancer, heart failure with reduced for preserved ejection fraction) or a success that came through another of that drug's targets, so the program's own reading stands.
* **The target is causal, but the program could not show it** (15%, 168 stops). Each stop takes one primary reason, in this order:
    * *The drug could not be dosed well enough* (7%): too little engagement, or a therapeutic window capped by effects elsewhere, as with BACE inhibitors in Alzheimer's disease and pan-PI3K inhibitors in breast cancer.
    * *The trial treated the wrong patients* (6%) *or at the wrong time* (17 stops): the target works in a subgroup, often one a biomarker selects, or at another stage of the disease, as in sepsis.
* **Unclear** (12%, 134 stops):
    * *The trial could not answer* (8%): too small, too short, or the wrong endpoint.
    * *Nothing settles it* (3%): mostly the only drug ever tried on the target in the disease, with sources that do not say why it failed.

Most not-causal calls rest on the target never working in the disease afterwards: no drug on it has worked in this disease, though drugs on it work in others or were tried again (70% of the calls). Counting only stops whose own sources show the target is not causal, the share is 22% of these stops rather than 74%.

Across all Phase 2 and 3 stops, a target that does not drive the disease accounts for 16%, against 11% of efficacy stops for drugs that never engaged their target. The split by disease area is below. Infectious-disease stops are the least often not causal and the most often unclear; every disease with at least ten such stops is in the appendix.

| Disease area | Stops | Target not causal | Target causal | Unclear |
| :---- | :---- | :---- | :---- | :---- |
| All areas | 1,148 | 74% | 15% | 12% |
| Oncology | 350 | 69% | 23% | 7% |
| Autoimmune | 132 | 79% | 10% | 11% |
| Neurology | 129 | 78% | 12% | 9% |
| Other | 129 | 87% | 2% | 12% |
| Respiratory | 81 | 79% | 6% | 15% |
| Psychiatry | 63 | 75% | 5% | 21% |
| Cardiovascular | 58 | 72% | 12% | 16% |
| Infectious disease | 46 | 37% | 37% | 26% |
| Gastroenterology | 38 | 76% | 11% | 13% |
| Ophthalmology | 38 | 76% | 11% | 13% |
| Endocrine | 29 | 52% | 34% | 14% |
| Metabolic | 20 | 80% | 10% | 10% |
| Allergy | 14 | 86% | 7% | 7% |
| Urology | 11 | 82% | 9% | 9% |
| Hematology | 10 | 60% | 20% | 20% |

![Phase 2 and 3 stops among 2008–2019 entries: by cause; the efficacy stops by what the evidence shows about engagement; and the stops where the drug engaged its target without benefit, by whether the target was causal](report/output/figures/why_stop.png)

**What each cause breaks down into.** Shares are of Phase 2 and 3 stops whose cause is sourced.

* **Sponsor decisions**: a source names the decision for 59% of these stops; the other 41% are the likely cause where no source gives one, and have no subcause. Where a source gives it, by subcause:
    * Other programs put first: 34%
    * Sponsor ran out of money or closed: 19%
    * Partner left: 11%
    * Commercial or competitive reasons: 10%
    * Only "business reasons" given: 10%
* **Positive readouts that went no further**, by subcause:
    * Sponsor's own reasons: 61% in all, chiefly other programs put first (27%)
    * Approved outside the US: 22%
    * Regulator declined it: 3%
    * No reason given: 12%
    * 40% have a likely rather than a sourced reason
* **Safety stops**, by subcause:
    * Harms in patients, mechanism not stated: 70%
    * Off-target toxicity: 12%
    * Animal toxicology findings: 7%
    * On-target toxicity: 10%
* **Operational stops**, by subcause:
    * Slow enrollment: 72%
    * COVID-19: 9%
    * Trials redesigned or replaced: 6%
* **Efficacy failures**, by what the evidence shows about target engagement (shares of all Phase 2 and 3 programs that stopped for efficacy or exposure):
    * Engaged its target, but the disease did not respond: 48%
    * No human evidence of engagement either way: 35%
    * Never engaged its target or reached adequate exposure: 11%
    * Trial design, population or endpoint: 7%

    Where engagement is known, 19% (17%–22%) were never engaged, as often in Phase 3 (17%) as in Phase 2 (20%); in 121 of them this is inferred because another drug on the same target worked. The first kind points to a gap in models of the disease, the third to a gap in models of dose and engagement.
* **Stops no source explains**, by signal:
    * Sponsor started no later trial: 29%
    * Drug dropped while its sponsor carried on: 20%

![Top: Phase 1, 2 and 3 stops by cause, phase entries 2008–2019, leaving out programs that did not actually stop or were not development programs; where no source states the cause, the likely cause is counted. Below: each cause broken down by subcause, one panel per phase. Solid: the stop's own text or a source states the subcause; pale: the search found it likely but no source says it; "not stated": the sources say no more than the cause; "cause likely, not sourced": the cause itself is only likely, so it has no subcause. For efficacy, the panels show what the evidence says about target engagement; programs whose efficacy failure was not attributed are those without an efficacy label](report/output/figures/stop_causes_by_phase.png)

**Over time.** Counting sourced and likely causes, and leaving out records that were not stops, efficacy or exposure was the cause of 50% of stops among programs entering in 2008–2011, 47% in 2012–2015 and 45% in 2016–2019; sponsor decisions 18%, 22% and 23%, and a positive readout not yet advanced 18%, 20% and 17%. Among entries from 2015 to 2025 (3,863 stops, many later programs still running), the shares are 41% efficacy or exposure, 26% sponsor decision and 19% positive readouts.

Safety counts only stops whose sponsor states a safety reason, and the classifier, tested on stops whose reason is known, often read safety stops as efficacy. Safety is therefore under-counted and the efficacy share is an upper estimate.


### By disease area and modality

![Likelihood of approval from Phase 1 by disease area (a) and by modality (b)](report/output/figures/approval_likelihood.png)

Disease areas rank differently from BIO's: the rank correlation with BIO's LOA across the 15 areas is 0.46 for all programs and 0.46 for US-developed ones. Across all programs, hematology programs reach approval most often (24.5%), then oncology, metabolic and allergy programs (13.7%, 13.6% and 11.4%), and cardiovascular, gastroenterology and urology programs least (4.7%, 3.6% and 3.4%). Among US-developed programs, endocrine (15.4%) and oncology programs (16.0%) come out far above BIO's 6.6% and 5.3%; for oncology, the window takes in the wave of immunotherapy and antibody–drug conjugate approvals, and an approval in a cancer subtype counts for the program's cancer. Ophthalmology (7.9%) falls well below BIO's 11.9%. Among modalities, monoclonal antibodies and antibody–drug conjugates reach approval most often across all programs (16.1% and 12.4%), and among the classes BIO also reports, antisense oligonucleotides (4.0%), peptides (5.2%) and gene therapies (6.8%) least. RNA interference, second in BIO's ordering, has too few entities resolved in Phase 3 here (most of its approvals came straight from Phase 2) to estimate, and CAR-T, first in BIO's ordering, is counted with the other cell therapies (4.0%) for the same reason. Across the 7 classes both estimate, the modality ordering agrees with BIO's (rank correlation 0.82).



## Predictive power of preclinical evidence

Human genetic evidence linking a program's target to its disease is the clearest preclinical signal of success. Programs whose target had it before entering the phase reached approval 2.72 times as often (25% against 9%), and Phase 2 programs with it advanced 1.93 times as often, more so the stronger the evidence and the closer it lies to the program's own disease. Genes recurrently mutated in the cancer and mouse genetics (mice with the target gene knocked out or mutated, not drugs tested in mice) also predict, though mouse genetics mostly rides along with human genetic support; the drug's own potency, selectivity and drug-likeness add little, no sharper version of any evidence picks better programs, and an approved drug on the target for a related disease predicts as strongly as genetics. Most programs enter on evidence that does not predict success, chiefly published animal studies of the drug and approvals on the target for unrelated diseases, and only 39% have any evidence that does, so it sorts individual programs only modestly (held-out AUC 0.601 without it, 0.634 with it).


### Evidence and design

Evidence is grouped by the experimental system that produced it: **human genetics** (inherited variants, tumour mutations in cancer, curated pathways), **in vitro and ex vivo** (diseased tissue and cell lines), **animals** (mouse genetics, and published studies of the drug itself), **human** (earlier drugs on the target), **the drug** (its measured binding, and published studies of it in healthy animals and of it acting on its target in people), and the target's **safety risk**, kept apart because it does not say the drug will work. Each kind of evidence is either about the target, that it is right for the disease, or about the drug. A kind that reaches only some programs, such as tumour genetics or cell-line screens in cancer, is compared only within them. Each program is scored for the evidence known **for its disease, as of the year before it entered the phase**. 10% of Phase 1 entrants had human genetic evidence for their disease.

Two outcomes are measured on programs entering a phase in 2008–2019. *Relative success* is the likelihood of approval with the evidence divided by that without it (Nelson et al. 2015; Minikel et al. 2024). The second is whether a Phase 2 program advanced to Phase 3 or approval within four years: Phase 2 is the first test of efficacy in patients, so it is where the evidence's claim about the disease is first put to the test. The evidence chart and its figures cover the 8,608 programs developed in the US (10,206 phase entries); the analyses that follow it cover all 8,768 programs, of which 4,672 entered Phase 2 and 16% advanced. The Phase 2 hypotheses, and the lines and hypotheses added on 2026-11-03, were registered before their outcomes were examined; the grouping of the lines into kinds of evidence was settled afterwards. Dating, matching, models and robustness checks are in the appendix.

### Which evidence predicts

![Relative success in reaching approval for each kind of evidence and its mutually exclusive groups, by the system that produced it, US-developed programs](report/output/figures/evidence_translates.png)

*How often US-developed programs that entered a phase in 2008–2019 went on to FDA approval when the evidence was known the year before they entered, relative to programs without it: 2× means twice as often. n: programs with the evidence. Rows are grouped by the system that produced the evidence; blue marks evidence about the target, purple evidence about the drug, orange the target's safety risk. Bold: a kind of evidence; indented: groups of its programs that do not overlap, so each program with the evidence sits in at most one. Filled dot: the whole 95% range sits on one side of 1×, so the difference is unlikely to be chance. Arrowhead: the range runs past the edge of the chart. Every line tried and the counts are in the appendix.*

**Human genetics predicts at every step.** US-developed programs whose target had inherited variants linked to the disease before entry reached approval 2.50 times as often (1.95–3.21; 31% against 12%), advanced from Phase 2 1.79 times as often, and stopped for efficacy less often (0.65×). Rare-variant and Mendelian evidence carries it (2.57× to approval, 1.87× at Phase 2), as Minikel et al. (2024) found; GWAS evidence goes with approval (1.62×) but not with advancing from Phase 2 (1.12×). Across all programs, rare-variant evidence keeps an independent effect with every other line held fixed (1.50×). Curated disease mechanisms (Reactome) sit mostly on targets that already have genetic support and add nothing clear (1.82×, 0.90–2.73).

**Tumour genetics predicts in oncology; mouse genetics predicts less.** A gene recurrently mutated in the cancer went with approval 2.02 times as often (1.16–3.45) and with advancing from Phase 2 (1.56×); requiring the mutation to match the drug's action adds nothing the data can show. Mouse genetics, a mouse with the target gene knocked out or mutated whose phenotype resembles the disease, gives 1.45× (1.12–1.88), but across all programs it adds little once genetics is known (1.17×): such mice mostly exist for targets with human genetic support.

**Diseased tissue and the target's safety risk carry nothing.** A change in the target's RNA level in diseased tissue does not go with approval (0.95×, 0.65–1.28). A target that does not tolerate loss of function, or whose knockout mouse dies, was no more likely to stop for safety (1.03×, 0.54–1.97).

**What earlier drugs on the target did predicts as strongly as genetics, in both directions.** An approved drug on the target for a related disease, the benchmark, goes with approval 1.91 times as often and with advancing from Phase 2 1.78 times as often. An approved drug on the target only for unrelated diseases goes with less success (0.70× to approval, 0.70× at Phase 2); the comparison includes the related-disease programs above, so a distant approval is at least no advantage.

Patient selection does not explain the results: holding biomarker-selected enrolment fixed leaves human genetics at 1.74× at Phase 2.

**Known only after entry.** Genome-wide CRISPR screens beyond cancer cell lines (Project Score's priority targets, neuronal screens) and DepMap's essential-gene list were first published in 2019, too late for any program in the window. With hindsight, screen hits go with success (1.94× to approval), mostly on oncology targets already validated, and essential targets with failure (0.43×), much of it from targets found essential after their programs had failed. The genetics result itself is not hindsight: across all programs, counting evidence known by 2026 instead of before entry weakens it to 2.08×.


**Published studies of the drug (exploratory).** Programs whose drug had already been studied in animals in the published literature did not reach approval more often: 0.74× as often for a study of the drug in an animal model of the disease, and 0.65× for its pharmacokinetics or target engagement measured in healthy animals. In Phase 2 the gap remains when disease area, modality, era, novelty and precedent are held equal (0.85×, 0.73–0.99). A published study showing the drug acting on its target in people made no clear difference (1.07×). The gap lies with smaller sponsors and with programs that lack human genetic support. Among Phase 2 programs of the 100 largest sponsor companies, those with a published animal-model study advanced as often as those without (20% against 20%); among smaller sponsors, whose programs more often had one (58% against 45%), they advanced less often (12% against 15%). With genetic support a published study went with more advancing (30% against 26%), without it with less (13% against 17%). Holding sponsor size and genetic support fixed as well leaves 0.86× (0.74–1.01). So a published animal record marks who develops a drug, and animal efficacy on its own is a weak basis for a program; it does not make one fail. These are comparisons within groups, not tests registered in advance. The searches found about three in four of the animal-model studies a blind hand search found, and fewer of the others (appendix).

### Which failure each kind of evidence prevents

![Which evidence goes with fewer or more Phase 1–3 efficacy stops, split by whether the drug reached its target](report/output/figures/efficacy_risk.png)

*How often programs with the evidence stopped for each kind of efficacy failure, relative to those without it, per phase entry. Here a ratio below 1 means fewer stops. Never adequately reached: tolerability capped the dose, the registry gives a dose, exposure or formulation reason, or human evidence shows exposure or engagement too low. Reached without response: the drug engaged its target and the disease did not respond. Adjusted for disease area, modality, entry period, novelty, target precedent and phase; a filled dot is a difference whose 95% range excludes 1.*

**Evidence that the target is right prevents the efficacy failures where the drug reached its target.** Human genetics went with 38% fewer stops where the drug engaged its target without benefit, mouse genetics resembling the disease 24% fewer, and a drug on the target already approved for the same or a very close disease 55% fewer; an approval for another disease did not (1.15×). None of these clearly changed how often a drug never adequately reached its target; a drug on the target approved for another disease went with 31% fewer such failures, at the edge of chance (0.43–1.10), as later drugs on a target someone has already drugged tend to reach it. A published study of the drug engaging its target in people is not tested against these failures ("not testable"), because they were judged from the same publications.

**Only evidence that the target causes the disease prevents the most common failure.** Splitting the stops where the drug engaged its target without benefit by failure mode (Section 1), rare-variant human genetics went with 68% fewer stops where the target was not causal, and a tumour mutation matching the drug with 47% fewer. Mouse genetics resembling the disease went with 29% fewer (0.71×, 0.53–0.96), a smaller effect at the edge of chance. Changes in diseased tissue did not clearly lower them (0.94×), and a measured binding affinity did not lower stops where the target was never reached (1.44×). Leaving out entries that stopped for a business, operational or positive-readout reason, which can no longer fail on efficacy, leaves rare-variant genetics at 0.30×. "Not causal" is read mostly from the target's later record, a drug on it that worked only in other diseases; among entries whose target had no approved drug for any disease at entry, where that record cannot be known in advance, rare-variant genetics stays at 0.28× (0.12–0.68), while the tumour-mutation and mouse-genetics ranges reach 1 (0.54× and 0.73×). Rates are per phase entry, adjusted as in the chart above; bold where the 95% range excludes 1.

| Evidence before entry (entries) | Target never reached | Target not causal | Wrong patients | Drug fell short |
| :---- | :---- | :---- | :---- | :---- |
| Human genetics, rare variants (677) | 1.05 (0.52–2.12) | **0.32 (0.16–0.66)** | not testable | 1.37 (0.51–3.69) |
| Human genetics, GWAS only (194) | **2.40 (1.03–5.57)** | 0.97 (0.50–1.90) | 0.87 (0.13–6.03) | 1.81 (0.42–7.83) |
| Tumour mutation matching the drug (778) | 1.55 (0.79–3.05) | **0.53 (0.32–0.88)** | 1.15 (0.32–4.10) | 1.46 (0.64–3.32) |
| Diseased tissue: RNA level differs (942) | **1.69 (1.01–2.83)** | 0.94 (0.68–1.29) | 1.28 (0.60–2.72) | 1.55 (0.72–3.33) |
| Mouse genetics resembling the disease (1,580) | 1.03 (0.59–1.79) | **0.71 (0.53–0.96)** | 0.57 (0.24–1.38) | 1.13 (0.55–2.33) |
| Binding to the target measured (1,720) | 1.44 (0.87–2.37) | **1.61 (1.26–2.05)** | 1.32 (0.66–2.65) | **2.56 (1.10–5.95)** |
| Animal model pharmacology (today the program's own drug) (4,798) | 1.10 (0.75–1.61) | **0.72 (0.60–0.88)** | 0.94 (0.55–1.58) | 1.37 (0.81–2.32) |
| A drug on the target approved for this disease (validated) (1,436) | 0.72 (0.42–1.20) | not testable | not testable | 1.63 (0.87–3.05) |
| A drug on the target approved for another disease (3,000) | 0.69 (0.43–1.10) | not testable | not testable | 1.44 (0.71–2.92) |

### What first proposed the target

For every target–disease pair whose first Phase 2 or 3 trial started in 2008–2019, on ClinicalTrials.gov or, from 2013, on China's drug-trial registry (175 targets were tested only there), an LLM searched the literature published before that trial for what first linked the target to the disease, and two further checks confirmed each answer against its cited source (appendix). A target is counted once per disease however many genes its drugs act on together: the subunits of the GABA-A receptor are one target, not sixteen. The 5,412 labelled gene–disease pairs make 3,243 targets, and a cited source dated before entry settles the origin of 2,729 of them.

![What first proposed the target for the disease, before its first Phase 2 or 3 trial](report/output/figures/target_origin_share.png)

*Targets first tested in Phase 2 or 3 in 2008–2019 whose origin a cited source dated before entry settles (2,729 of 3,243); each share is of those 2,729. Of the rest, 495 are unclear, 10 are disputed between the two checkers and 9 could not be labelled.*

**Genetics' share of new targets rose, and its targets were among the most often approved.** Human genetics first proposed 4% of the targets first tested in 2008–2011 and 7% of those first tested in 2016–2019, while changes in diseased tissue and drug-like changes in animal disease models together held near half throughout. Within 6 years of first entry, 16% of human-genetics targets had a drug approved for the disease, against 7% of diseased-tissue targets and 3% of animal-model targets.

![Targets with an approved drug for the disease within six years by what first proposed them, and those approvals summed over the years the targets were first tested](report/output/figures/target_origin_yield.png)

*Targets (the genes one drug acts on in a disease, counted once) first tested in Phase 2 or 3 in 2008–2019, not already validated by an approved drug for the disease, whose origin is settled (2,510). a, the share whose disease gained an FDA-approved drug acting on the target within 6 years of first entry, with its 95% range; every target has had the full 6 years. b, those approvals summed from 2008 by the year the target was first tested (191 in all); the slope is how many validated targets each year's new targets produced.*

**Few targets were first proposed by genetics.** Genetics of any kind, inherited human variants, the tumour's own mutations or mouse genetics, first proposed 15% of settled targets. Most targets came from a change seen in diseased tissue (23%), a drug-like change in an animal model of the disease (23%) or an earlier drug on the target approved for another disease (11%), followed by clinical observation (8%) and work in primary human cells (6%).

**Where targets come from depends on the disease area.** In oncology a change in tumour tissue first proposed 43% of new targets. In most other areas a drug-like change in an animal disease model was the most common origin, 36% of targets in neurology and 31% in cardiovascular disease. Human genetics first proposed about a fifth of targets only in hematology (24%) and metabolic disease (21%), and almost none in oncology, where the tumour's own mutations take its place.

![What first proposed the target, by disease area](report/output/figures/target_origin_by_area.png)

*The twelve largest disease areas. Each bar is an origin's share of the area's new targets (genes one drug acts on in a disease, counted once) first tested in Phase 2 or 3 in 2008–2019, with a settled origin and not already validated by an approved drug for the disease; n is the area's count. Rows and colours as in the first chart; the scale is shared.*

**Targets first proposed by a biomarker or a tissue change may stop more often as "not causal", but this was not confirmed.** One test was registered before it was run: entries whose target was first proposed by an observational biomarker or a diseased-tissue change stop because the target was not causal more often than entries whose target was first proposed by human genetics. They did so 1.45 times as often per entry (17% against 7%), the direction registered, but the 95% interval (0.77–2.74) includes 1: human genetics first proposed few targets, and only 12 of its 174 entries stopped this way. No registered sensitivity analysis changes the conclusion (appendix).

![Share of Phase 2 and 3 entries that stopped because the target was not causal, by what first proposed the target](report/output/figures/target_origin_not_causal.png)

*Phase 2 and 3 entries 2008–2019 developed in the US, by the one origin their target–disease pairs share, with the share that stopped because the target was not causal for the disease and its 95% range. Blue: the groups the registered test compares. Gray rows are shown for reference: a target validated at entry already had a drug approved for the disease, and unclear or unanswered origins are not settled. Origins with fewer than 20 entries are left off.*

Most "not causal" calls rest on the target never later working in the disease rather than on a trial that showed it, so the comparison is largely about which origins lead to targets that never succeed; an earlier drug approved for another disease is shown apart, because that approval is the record that labels most of its stops "not causal".

**Targets chosen from genetics were approved about twice as often.** Programs whose target was first proposed by human or tumour genetics reached approval 1.96 times as often as programs whose target came by any other settled route (1.43–2.68), and fewer of them stopped because the target was not causal (0.52×, 0.31–0.87). Replacement therapies, where the drug is itself the missing protein or gene (enzyme or clotting-factor replacement, gene therapy), account for 59 of the genetics programs; without them the ratio is 1.80 (1.23–2.64). Genetics-first programs were more often in metabolic, blood and eye disease, newer, and more often gene therapies, oligonucleotides or proteins (appendix). Holding disease area, modality, entry period, novelty and phase equal, as a robustness check, leaves approval at 1.81 times as often (1.37–2.40) and the not-causal stops at 0.76× (0.47–1.23), a range that includes 1.

![How often programs were approved, and stopped because the target was not causal, by what first proposed the target, relative to every other route](report/output/figures/target_origin_routes.png)

*Phase 2 and 3 entries 2008–2019 developed in the US whose target–disease pairs share one settled origin. Each route against every other settled route, unadjusted risk ratios; adjusting for disease area, modality, entry period, novelty and phase, as in the registered test, is a robustness check (appendix). Blue, approval; orange, a stop because the target was not causal. Rows run from most to least often approved, with human and tumour genetics pooled at the top. Programs that stopped although the target was causal count as not stopping for a non-causal target. For an earlier drug approved for another disease, that approval is itself much of what labels a stop not causal.*


### What predicts safety failures

![Which safety evidence goes with more Phase 1–3 safety stops, with efficacy stops as a control](report/output/figures/safety_risk.png)

*How often programs with each safety signal stopped for safety, and for efficacy as a control, relative to those without it, per phase entry. Here a ratio above 1 means more stops. Adjusted as in the efficacy chart (exploratory).*

**Nothing clearly predicts safety stops; a safety stop on the same target comes closest.** Safety risk is a property of the target and the drug, not of the target's link to the disease, so it rests on other evidence. Programs on a target where an earlier drug had stopped for safety stopped for safety 1.45× as often (0.89–2.35); a range that only just reaches 1, for a line chosen after the standard flags showed nothing, so it is at most a lead. The standard flags are weak: people rarely carrying broken copies of the gene or mice without it dying young went with 1.45× as many safety stops, a range (1.02–2.08) that only just excludes 1, and mutant mice with any abnormality in a vital organ system (1.43×) and a drug binding another protein within 10-fold of its target (1.04×) did not clearly differ. Safety stops include those where on-target toxicity cancelled the benefit. Only about one program in 48 stops for safety, and stops traced to a cause under-count safety, so the data can show only a large effect. Against efficacy stops, which they should not predict, only a vital-organ phenotype differs (0.81×), most likely because a strong mouse phenotype also marks a target with real biology.

### What programs enter on

Only 39% of the 10,206 US-developed phase entries had any of the evidence that predicts approval: genetic support, a gene recurrently mutated in the cancer, mouse genetics resembling the disease, or a drug on the target approved for a related disease. Most of the rest still had evidence of a kind the field relies on.

| What the program had before entering the phase | Share of entries |
| :---- | :---- |
| Evidence that predicts approval (any of the four above) | 39% |
| A published study of the drug itself (an animal model of the disease, healthy animals, or target engagement in people) | 71% |
| A drug on the same target approved, for any disease | 43% |
| Binding to its target measured at 100 nM or better | 14% |

Of the entries with no predictive evidence, 69% had a published study of the drug, which in these data goes with less success, not more, and 24% were on a target approved only for unrelated diseases, which also goes with less success (0.70×). 25% had none of the evidence measured here; they rest on the sponsor's unpublished data or reasoning from mechanism. Entering a trial requires evidence of safety, not of efficacy, and the decision to advance from Phase 2 rests on the sponsor's own trial results, which no public source shows. A line counts here only where it is known to be present.

### Does stronger or more specific evidence help?

![Likelihood of approval by strength of human genetic support](report/output/figures/genetic_strength.png)

![Phase 2 programs advancing within four years, by where the target's germline genetic evidence lay](report/output/figures/s3_specificity.png)

Approval rises with the strength of genetic support, from 9% with none to 30% where it is strong. It also depends on how close the evidence lies to the program's disease: outside oncology, Phase 2 programs advanced at 12% with no germline genetics on the target, 15% with evidence only for unrelated diseases, 22% for a related disease and 27% for the disease itself, and the same target does better in the diseases its genetics points to (odds ratio 2.93).

Beyond that, sharper versions do not help. Among programs with germline genetics, strong GWAS evidence (0.68), Mendelian evidence (1.01) and genetics pointing the drug's way (1.15) did no better than the rest; nor did a close phenotype match (1.18) or mouse genetics pointing the drug's way (1.17) among programs with mouse genetics, or a driver matching the drug among oncology programs with a driver (0.99). Direction could not be tested properly: of the Phase 2 programs with genetic support, 281 acted in the direction the genetics favoured and only 11 against it, because sponsors almost never develop against an established mechanism.


### Biology or sponsor commitment?

![a, the risk ratio of advancing from Phase 2 within four years for programs with genetic evidence for their disease, as reported, with sponsor size, with each large sponsor compared with itself, and within sponsor-size tiers. b, for each large sponsor with at least three programs of each kind, the share of its genetically supported Phase 2 programs that advanced against the share of its other programs. c, at the first randomised Phase 2 efficacy trial, the risk ratio of meeting the primary endpoint and of advancing after a met or a missed endpoint](report/output/figures/sponsor_confound.png)

Advancing from Phase 2 is partly a sponsor's decision, so genetically supported programs might do better because sponsors back them harder, not because their biology is right. Two checks point mostly to the biology.

**It is not who runs them.** Genetically supported programs are about as common at the largest sponsors as at the smallest (11% of Phase 2 programs at the 20 largest, 12% at sponsors outside the top 100). Adding sponsor size to the model leaves the risk ratio of advancing at 1.91 (1.93 as reported), and comparing each of the 24 largest sponsors only with itself leaves it at 1.89. The advantage holds in each size tier, from 1.73× at the 20 largest to 2.01× at the smallest. At 23 of the 39 large sponsors with at least three programs of each kind, genetically supported programs advanced more often than the sponsor's others (32% against 22% on average).

**Most of the advantage shows at the readout, which the sponsor does not choose.** For the 1,476 programs whose first randomised Phase 2 efficacy trial has a readable result, genetically supported programs met the primary endpoint more often (46% against 29%; 1.41×, 1.12–1.78). Given the readout, they advanced only somewhat more often: after a met endpoint (53% against 37%; 1.38×, 1.01–1.89), at the edge of chance, and after a missed one (15% against 12%), not clearly. Some extra backing cannot be ruled out: genetic support lowered stops for sponsor decisions about as much as stops for lack of efficacy (ratio of the two effects 1.16, 0.74–1.80). Approval, which needs the FDA to accept the Phase 3 data, shows the advantage too (2.72×).


### Confirmatory hypotheses

![The pre-registered hypotheses](report/output/figures/s3_hypotheses.png)

Two of the seven registered hypotheses hold after correction for multiple testing. Genetics for the disease predicts advancing within a target, across the 78 targets developed in several diseases (odds ratio 2.93, 1.97–4.35), so the signal is not only that some targets are better than others. And outside oncology, genetics for the disease goes with advancing (risk ratio 1.71, 1.19–2.47; Holm p = 0.02); only evidence for the disease itself, not a related or unrelated one, differs from none.

The other five are not supported. Open Targets' direction-of-effect fields could not test direction (they mislabel gain-of-function genes such as PCSK9 and MYH7; the appendix gives the replacement analysis). Genetic support lowered efficacy stops (0.64) but business stops by about as much. Its effect did not clearly weaken from proximal to distal endpoints. The target's safety risk did not predict safety stops, which are under 2% of programs. A gene recurrently mutated in the cancer whose mutation matches the drug went with advancing (1.51) but not beyond chance across seven tests.

Three hypotheses about the drug itself were added before any of their outcomes were examined, and tested on US-developed programs; none holds. At least 10-fold selectivity over measured off-targets did not raise the chance of advancing from Phase 2 (N1, 1.00, 0.66–1.50); nor did drug-like properties (0.90) or, in neurology and psychiatry, brain-penetrant properties (1.45, 0.78–2.68) (N2); nor, outside oncology, did potency of 100 nM or better once human genetics and drug-likeness were held fixed (N3, 1.04, 0.77–1.41). Holm-corrected across the three, the smallest p is 1.00.


### By disease area

![Relative success of human genetics and of mouse genetics by disease area](report/output/figures/genetics_by_area.png)

Human genetic evidence goes with approval in every area group with enough programs to measure it, clearly so in all but immunology and inflammation, and its effect does not differ measurably between them (p = 0.66 for the difference at Phase 2). It is largest in cardiometabolic and endocrine diseases (3.32×, 26% against 8%) and neuroscience (2.65×), smaller in oncology (2.02×), and least clear in immunology and inflammation (1.54×, 0.67–2.51), where much of the evidence is GWAS. Hematology and the other areas have too few genetically supported programs to estimate. Leaving out any one group keeps the pooled relative success between 2.48 and 3.12.

A gene recurrently mutated in the cancer gives 1.98× in oncology. Mouse genetics goes with approval in neuroscience (1.87×), leans the same way in cardiometabolic disease (1.54×) and immunology (1.58×), and does not in oncology (1.09×). A change in the target's RNA level in diseased tissue is the one line whose effect differs between groups (p = 0.01), going the wrong way in immunology (0.44×); with several lines and groups tested, this is a lead, not a finding.


### The drug's own pharmacology

The drug's own laboratory pharmacology is measured for small molecules only: the bioactivity database holds no potency measurements for antibodies, and the affinities published for them are almost all 100 nM or better, so a threshold would not separate them. Of 6,228 US-developed small-molecule entries, 1,448 had a published potency of 100 nM or better at the primary target before entry. They reached approval 1.47 times as often (1.04–1.99; 1.87× at 10 nM or better), but did not advance from Phase 2 more often with disease area, modality, novelty and precedent held fixed (1.08×, 0.83–1.41), and outside oncology potency adds nothing once human genetics and drug-likeness are known (1.04×). At least 10-fold selectivity over the off-targets measured (1.34×), drug-like properties (0.98×) and, in neurology and psychiatry, properties that let a molecule cross into the brain (0.88×) show no association with approval.

The fair reading is that a drug well short of 100 nM at its target rarely succeeds, not that more potency helps; and because promising drugs attract more papers, a measurement is partly a marker of a well-studied program. The molecule's properties as a kind, drug-likeness or for brain diseases brain penetrance, show nothing among small molecules (0.98×): nearly all of them are drug-like.


### What this means

* **Disease-specific human genetics carries over.** It fades as the evidence moves away from the disease, holds within a target, does not come from hindsight, and roughly doubles the chance of reaching Phase 3. It holds at sponsors of every size and within the same sponsor, and shows mostly as more Phase 2 trials meeting their primary endpoint, which the sponsor does not choose.
* **It is a filter, not a forecast.** Nearly three in four genetically supported Phase 2 programs still did not advance, most programs that advanced had no such evidence, and sharper versions of the evidence did not pick better programs. Added to disease area, modality, novelty and entry year, the evidence raises the held-out AUC for predicting approval only from 0.60 to 0.63 (appendix).
* **No kind of endpoint shows it clearly.** Genetically supported trials missed regulatory surrogates less often in trials with posted results, but the interval spans no effect; on clinical scales, events and survival the difference is small or not demonstrable.
* **Other preclinical evidence adds less.** Tumour genetics helps in oncology; mouse genetics helps mostly by riding along with human genetics; RNA changes in diseased tissue, curated disease mechanisms and the drug's own potency, selectivity and drug-likeness add nothing reliable.
* **Some questions cannot be answered from what sponsors ran.** Almost no program went against an established genetic mechanism, and registries rarely record safety as the reason a program stopped.



## Historical case studies

The cases below each looked strong on mechanism, cell and animal evidence, and failed in humans.

| Drug (indication) | Evidence that looked strong | Why it failed |
| :---- | :---- | :---- |
| BACE1 inhibitors: verubecestat, lanabecestat, atabecestat (Alzheimer's disease) | Crystal structures; Aβ lowering in cells and animals; a protective human *APP* variant (A673T) that reduces BACE1 cleavage; CSF Aβ down 50–90% in Phase 1 | No slowing of decline. In the verubecestat (prodromal) and atabecestat (preclinical) trials cognition worsened early, with a dose-related effect that reversed after stopping, consistent with BACE1's other neuronal substrates. Reducing Aβ production did not help people who already had plaques; antibodies that clear plaque (lecanemab, donanemab) later slowed decline modestly. ([Egan 2018](https://doi.org/10.1056/NEJMoa1706441); [Egan 2019](https://doi.org/10.1056/NEJMoa1812840); [Sperling 2021](https://doi.org/10.1001/jamaneurol.2020.4857)) |
| Torcetrapib and later CETP inhibitors (cardiovascular disease) | Raised HDL in people with CETP deficiency; HDL up 60–70% as predicted; less atherosclerosis in rabbits | Torcetrapib increased deaths by 58% (93 vs 59) and major cardiovascular events by 25%, probably through an off-target rise in aldosterone and blood pressure. Dalcetrapib and evacetrapib raised HDL without cutting events. Anacetrapib cut major coronary events by 9%, in line with its modest non-HDL-cholesterol lowering, and was not filed. ([Barter 2007](https://doi.org/10.1056/NEJMoa0706628); [Schwartz 2012](https://doi.org/10.1056/NEJMoa1206797); [Lincoff 2017](https://doi.org/10.1056/NEJMoa1609581); [HPS3/TIMI55–REVEAL 2017](https://doi.org/10.1056/NEJMoa1706444)) |
| Semagacestat (Alzheimer's disease) | Aβ lowering in cells and mice; dose-dependent 47–84% cut in CNS Aβ production in a small human kinetic study | Did not slow decline. At the higher dose, daily function worsened significantly faster than on placebo and cognition trended worse. Patients had more skin cancers, infections and weight loss, consistent with blocking γ-secretase substrates such as Notch. ([Doody 2013](https://doi.org/10.1056/NEJMoa1210951)) |
| Solanezumab, bapineuzumab (Alzheimer's disease) | Aβ binding; plaque prevention in transgenic mice; peripheral Aβ engagement (solanezumab) and partial plaque lowering on PET in APOE4 carriers (bapineuzumab) | No cognitive benefit across several Phase 3 trials. Solanezumab binds soluble Aβ and did not remove plaque; bapineuzumab's dose was capped by brain swelling (ARIA). Antibodies that cleared plaque more deeply later slowed decline modestly, so these failures look more like insufficient target engagement than a misleading mouse model. ([Doody 2014](https://doi.org/10.1056/NEJMoa1312889); [Salloway 2014](https://doi.org/10.1056/NEJMoa1304839)) |
| TGN1412 (B-cell leukemia, rheumatoid arthritis) | Cynomolgus monkeys tolerated 500 times the human starting dose | All six volunteers who received the drug developed a cytokine storm within 90 minutes. Unlike in the monkeys used for toxicology, human CD4+ effector memory T cells carry CD28. The starting dose already occupied most CD28 receptors; human-cell assays and dosing from the minimal anticipated biological effect level would have flagged the risk. ([Suntharalingam 2006](https://doi.org/10.1056/NEJMoa063842); [Eastwood 2010](https://doi.org/10.1111/j.1476-5381.2010.00922.x); [Stebbings 2007](https://doi.org/10.4049/jimmunol.179.5.3325)) |
| Fialuridine (hepatitis B) | Clean toxicology in mice, rats, dogs and monkeys | Seven of 15 patients developed liver failure with lactic acidosis: five died and two needed transplants. Human ENT1, unlike the rodent transporter, is targeted to mitochondria and carries the drug into them. ([McKenzie 1995](https://doi.org/10.1056/NEJM199510263331702); [Lee 2006](https://doi.org/10.1074/jbc.M513825200)) |

## Appendix

### Data

| Source | What it gives | Version |
| :---- | :---- | :---- |
| ClinicalTrials.gov API v2 | Every interventional drug, biological, genetic or combination-product study: phases, status, dates, sponsor, arms, interventions, conditions, sites, why stopped, posted results | Snapshot 2026-11-02 (227,130 studies) |
| PubMed | Results papers linked to completed trials without posted results (registry RESULT/DERIVED references and the NCT secondary identifier) | Retrieved 2026-11-02 |
| Drugs@FDA, FDA approval letters, openFDA labels | NDA/BLA applications, submissions and action dates; 6,739 approved uses read from 2008–2026 approval letters; current Indications and Usage text | Retrieved October 2026 |
| CBER yearly approval pages, product pages and letters | 229 biologics applications (vaccines, blood products, cell and gene therapies) and their 2015–2025 approval actions, verified by an independent second enumeration | Retrieved October 2026 |
| FDA Global Substance Registration System | UNII substance identifiers and every registered name (official, common, code, brand) | 2026-08-04 |
| MONDO | Disease ontology and hierarchy | 2026-10-06 |
| Open Targets Platform | Target–disease evidence items by data source, each dated by when it became known | 26.09 |
| Open Targets Platform evidence | Every evidence row behind those associations for drug targets, with its date, direction of effect, confidence and source detail; mouse-model phenotypes | 26.09 |
| Mammalian Phenotype ontology | Mouse phenotype hierarchy (knockouts lethal before weaning) | Retrieved October 2026 |
| gnomAD | Loss-of-function constraint (LOEUF) | v4.1 |
| DepMap | Common-essential genes from CRISPR (Chronos) screens | Public 19Q4 to 24Q4, the last release of each year |
| HGNC | Approved human gene symbols with previous symbols and aliases | 2026-10-16 |
| ChEMBL | Drug mechanisms of action, as hints for target assignment | 37 |
| ChEMBL bioactivities | Potency, affinity and selectivity measurements of each entity's molecules, dated by the year of the paper, patent or dataset that reported them | 37 (137,580 measurements) |

Per-source detail (who compiles each source, what this analysis takes from it, raw response shape and a sample record) and the tables behind the main tab's figures are in the Appendix detail tab.

### How programs are counted

* **Trial:** a registered interventional study listing Early Phase 1 to Phase 3. A Phase 1/2 trial counts as Phase 2 and a Phase 2/3 trial as Phase 3. Withdrawn trials never enrolled and are left out.
* **Molecular entity:** the active substance, whatever its brand, sponsor code, dose or salt, resolved to its FDA UNII substance where one exists. Biosimilars fold into their reference entity.
* **Disease:** the MONDO term for the condition the trial treats, without line, stage, biomarker or age qualifiers.
* **Program:** one entity developed for one indication. An indication groups the entity's MONDO diseases the way a sponsor runs them as programs (prostate cancer with castration-resistant and metastatic prostate carcinoma; diffuse large B-cell and follicular lymphoma kept apart), decided by an LLM for each entity. A disease that MONDO files other diseases under keeps its own program when it is a development indication of the entity; only grouping terms such as cancer, lymphoma or leukemia are folded into the specific programs they contain. An entity belongs to a program only in trials where it is the investigational agent, not a comparator or background therapy. Each industry trial's purpose is classified first: bioequivalence, formulation, food-effect, interaction and other product-support studies (10,654 trials) belong to no program; a first-in-human study or a basket across several diseases counts as Phase 1 only for the program the sponsor pursued next.
* **Phase entry and outcome:** a program enters a phase when its first industry-sponsored trial of that phase starts. It *advanced* when a later-phase trial in its disease started (any sponsor) or the FDA approved the entity for the disease. A trial that has not started, because it is still not yet recruiting or its record went silent before its estimated start date, marks neither entry nor advancement. A program is *suspended* when none of its trials, nor the trial that marked its Phase 1 entry, has been active within 24 months of the snapshot (2026-11-02); otherwise it is still running and *censored*. A suspended program that stop tracing found had gone on (appendix on stops) instead advanced, if a later-phase trial started anywhere by the snapshot, or is censored, if its development went on within 24 months of it; one that was never a development program, but an academic study using an approved drug as a research tool or a drug-interaction or dosing study, is left out. Programs whose entity was already approved for the disease are lifecycle programs and are left out; an approval dated only as before 2008 (the first approval letters read) is placed at the entity's first FDA approval, the earliest it could have happened. As in BIO's report, a phase a program skipped (Phase 1 straight to Phase 3, or approval from Phase 2) counts as a success in that phase, each phase's success rate is advanced ÷ (advanced + suspended), and LOA is their product. *US-developed* programs are those with a US-sited industry trial in the phase; a cohort with fewer than ten entities resolved in a phase gets no LOA.
* **Approval:** FDA approval of the entity for the program's disease, a subtype or population of it, or a broader approved class that includes it, judged from the dated approval letters, original-approval dates and labels of every application of the entity (CDER and CBER).

### How LOA moves with each definition

| Cohort or definition | Phase 1 → 2 | Phase 2 → 3 | Phase 3 → approval | LOA (95% CI) |
| :---- | :---- | :---- | :---- | :---- |
| All programs | 57.7% | 31.5% | 43.3% | 7.9% (7.0–8.7) |
| Programs with a US-sited industry trial in the phase | 58.8% | 34.0% | 57.1% | 11.4% (10.3–12.7) |
| Entity not yet FDA-approved at phase entry | 57.1% | 29.8% | 43.7% | 7.5% (6.7–8.2) |
| Entity already FDA-approved for another disease | 61.1% | 42.8% | 41.9% | 11.0% (8.3–14.0) |
| Suspension lag 12 months | 56.8% | 30.7% | 42.1% | 7.3% (6.5–8.1) |
| Suspension lag 18 months | 57.1% | 31.0% | 42.7% | 7.6% (6.8–8.3) |
| Suspension lag 36 months | 59.1% | 32.3% | 44.6% | 8.5% (7.6–9.4) |
| Uncertain approvals counted as approved | 57.7% | 31.5% | 43.3% | 7.9% (7.1–8.7) |
| Shared trials mark entry for every program of the entity | 74.9% | 44.0% | 46.1% | 15.2% (13.1–17.3) |
| Including vaccines | 56.2% | 31.0% | 42.3% | 7.4% (6.6–8.2) |
| Phase entry 2015-2025 (many programs still running) | 58.7% | 38.3% | 44.9% | 10.1% (9.1–11.1) |
| Phase entry 2015-2025, developed in the US | 57.1% | 37.8% | 58.5% | 12.6% (11.2–14.1) |
| Registry only: stops tracing found had not stopped counted as stops | 54.8% | 29.9% | 42.2% | 6.9% (6.2–7.7) |
| Registry only, developed in the US | 56.4% | 33.1% | 56.3% | 10.5% (9.4–11.7) |

### Change over time

Success rose across the window. Programs that entered a phase in 2008–2011 reached approval from Phase 1 6.3% of the time; those that entered in 2016–2019, 10.0% (10.0% and 12.8% for US-developed programs). The gain came in the later phases: Phase 2 success rose from 28.0% to 35.1% and Phase 3 from 37.6% to 50.3% (54.2% to 61.4% for US-developed programs), while Phase 1 success fell slightly, from 59.7% to 56.7%.

| Phase entry | Entities | Phase 1 → 2 | Phase 2 → 3 | Phase 3 → approval | LOA (95% CI) | US-developed: Phase 3 → approval | US-developed: LOA (95% CI) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| 2008–2011 | 2,706 | 59.7% | 28.0% | 37.6% | 6.3% (5.3–7.3) | 54.2% | 10.0% (8.5–11.6) |
| 2012–2015 | 2,821 | 57.3% | 31.2% | 41.1% | 7.3% (6.1–8.8) | 54.5% | 11.3% (9.4–13.3) |
| 2016–2019 | 3,591 | 56.7% | 35.1% | 50.3% | 10.0% (8.6–11.4) | 61.4% | 12.8% (10.9–14.7) |

Two features of the registry bear on these trends.

* **Phase 1 registration grew more complete.** US law has required registration of Phase 2 and 3 trials since late 2007 but exempts Phase 1, and journals require it only for trials that are published. Industry Phase 1 registrations grew through the window, partly because more programs were run and partly because more were registered. Programs that fail in an unregistered Phase 1 never enter the count, so the earlier Phase 1 rates may be the more flattering, and the slight fall in Phase 1 success may reflect registration rather than development.
* **Later entrants have had less time.** A program that entered a phase in 2008 has had eighteen years to resolve; one that entered in 2019, about seven. The share of programs still running rises in the latest years, most in Phase 3 (in parentheses below), so those years' rates rest on the programs that resolved first.

| Phase entry year | Phase 1 → 2 (share still running) | Phase 2 → 3 (share still running) | Phase 3 → approval (share still running) |
| :---- | :---- | :---- | :---- |
| 2008 | 59% (4%) | 26% (3%) | 36% (10%) |
| 2009 | 60% (1%) | 27% (3%) | 43% (7%) |
| 2010 | 61% (5%) | 28% (5%) | 33% (12%) |
| 2011 | 59% (4%) | 32% (4%) | 38% (12%) |
| 2012 | 56% (6%) | 28% (6%) | 38% (11%) |
| 2013 | 53% (6%) | 30% (6%) | 39% (14%) |
| 2014 | 61% (3%) | 32% (7%) | 43% (13%) |
| 2015 | 58% (7%) | 35% (9%) | 44% (15%) |
| 2016 | 56% (7%) | 36% (12%) | 53% (16%) |
| 2017 | 64% (9%) | 36% (14%) | 52% (26%) |
| 2018 | 53% (12%) | 31% (21%) | 44% (31%) |
| 2019 | 54% (16%) | 38% (20%) | 52% (36%) |

The table below shows what keeps a program counted as running, among programs that entered a phase in 2008–2019 and are still running at the snapshot. A program with no US approval keeps running as long as any trial in its disease is under way, so an extension or long-term study can hold it there after its development has in effect ended; such programs stay out of the success rates rather than counting as stops. They are 29% of still-running Phase 3 programs; counting them as stopped instead would move the Phase 3 success rate from 43.3% to 40.6%, and the Phase 2 rate from 31.5% to 31.2%.

| Phase entered | Still running | A trial of the phase or a later one is under way | Only an extension, long-term or earlier-phase study is under way | Its last trial ended within the past 24 months | The registry shows it stopped, but tracing found development going on |
| :---- | :---- | :---- | :---- | :---- | :---- |
| Phase 1 | 491 (7% of entrants) | 173 (35%) | 23 (5%) | 275 (56%) | 20 (4%) |
| Phase 2 | 660 (10% of entrants) | 342 (52%) | 54 (8%) | 214 (32%) | 50 (8%) |
| Phase 3 | 450 (19% of entrants) | 217 (48%) | 131 (29%) | 83 (18%) | 19 (4%) |


### How each label was made, and how good it is

Every judgement in this analysis is an LLM call (Claude) that reads the source record and returns a structured answer, stored with its prompt, input, model and code version. Disease mapping, entity resolution, trial purpose and roles, approvals, stop reasons, trial outcomes, modality, disease area and targets were all made this way, not with keyword rules. For each high-stakes label, a seeded random sample was re-derived independently by agents working from the primary sources (registry records, PubMed, Drugs@FDA, DailyMed, CBER pages) before they saw the stored answer. Agreement counts answers judged correct or defensibly different under the same rules.

| Label | Audited | Agreement (95% CI) | Wrong |
| :---- | :---- | :---- | :---- |
| Condition → MONDO disease | 100 | 99% (95%–100%) | 1 |
| Intervention name → molecular entities | 100 | 94% (88%–97%) | 6 |
| FDA application → molecular entities | 100 | 95% (89%–98%) | 5 |
| Approval letter → approved uses | 60 | 100% (94%–100%) | 0 |
| Supplement label or review → approved uses (no letter) | 20 | 95% (76%–99%) | 1 |
| Trial stop reason | 30 | 97% (83%–99%) | 1 |
| Primary endpoint met / not met (posted results) | 60 | 100% (94%–100%) | 0 |
| Primary endpoint met / not met (results papers) | 30 | 100% (89%–100%) | 0 |
| Approval (sampled as approved, dated from 2008) | 25 | 100% (87%–100%) | 0 |
| Approval date (sampled as approved, dated from 2008) | 25 | 100% (87%–100%) | 0 |
| Approval (sampled as approved before 2008) | 15 | 100% (80%–100%) | 0 |
| Approval (sampled as not approved, Phase 2+ programs) | 31 | 100% (89%–100%) | 0 |
| Approval (sampled as uncertain) | 12 | 75% (47%–91%) | 3 |

Each error pattern these audits found was fixed at its source and the affected labels re-derived, not patched by hand. The latest round was a full rebuild: trials whose only interventions are combination products or genetic agents were added; each condition is mapped with its trials' titles and start years, so that it is read as its sponsors meant it (SARS wording in trials from 2020 on is COVID-19); a condition mapped only to a broader term no longer starts a program of its own; development codes resolve to the parent substance rather than a salt, hydrate or formulation; FDA products link only their principal active ingredients; efficacy supplements with no FDA letter are read from their label or review; approval judgements see each program's trial eligibility criteria and the disease's full ancestry; publication-based outcomes are judged against the registered primary outcomes; and endpoint classes are decided knowing the drug's targets. The figures above come from fresh samples drawn after that rebuild. The remaining entity errors are mostly development codes whose nonproprietary name is too recent for the FDA substance registry to list the code, and a few nutrients and excipients registered only as an unspecified form. Programs whose approval is judged "uncertain" (16 of 22,723 judgements) count as not approved; counting them as approved instead moves no rate by more than a tenth of a percentage point (sensitivity table). The approval audit's strata are those of the judgements it sampled.

Three labels were also compared with the decisions their revised prompts replaced. Trial purposes and roles agree with the earlier decisions on 98% and 97% of trials, and disease mapping chose the same MONDO term for 91% of conditions. ClinicalTrials.gov's own MeSH indexing is no substitute: its terms belong to a study rather than a condition, so only 43% of condition strings can be given one, and where both routes name a disease, MeSH carried to MONDO agrees with the mapping for 60% (24% broader, 11% another disease) and gives a disease to 520 conditions that are not diseases, such as healthy volunteers; a hand review of 20 disagreements favoured the mapping 6 times to MeSH's 1. Modality, disease area and targets were not audited. The Phase 2 endpoint classes were audited on a seeded sample of trials, and the mechanism and mouse-model labels were spot-checked (Phase 2 analysis).

### How stops were traced and efficacy failures classified

**Tracing the stops the registry does not explain.** Every Phase 1, 2 and 3 program that entered from 2008 to 2025 and stopped was traced (7,065 Phase 2 and 3 programs, 3,943 Phase 1); the report's figures use the 2008–2019 entries. Where the registry gives no usable reason, a model read the program's trials (records, posted results, linked papers) and signals of what happened next: whether the drug went on in other diseases, whether its sponsor started any trial afterwards, and whether drugs on the same target stopped at the same time. It then searched the web for company releases, SEC filings, pipeline updates, conference reports and trade news, with ClinicalTrials.gov excluded. It named a cause only where a source supported it, citing only pages its own searches returned, and separately gave a *likely* cause, its best inference from context, where no source says.

**How well the tracing does.** The same procedure was run on 150 stops whose registry does state a reason, drawn at random across causes, with the reason removed and ClinicalTrials.gov blocked. It named a sourced cause for 83% of them, and that cause matched the registry's for 73% (κ = 0.65); the likely cause matched for 67% (κ = 0.58). Accuracy differs by cause. Efficacy or exposure stops were recognised 78% of the time, and only 80% of the stops it called efficacy or exposure were such stops in the registry: safety stops were often read as efficacy (companies announce both as an unfavourable benefit–risk), and sponsor decisions and operational stops were confused with each other (64% and 44% recognised). The efficacy share after tracing is therefore an upper estimate, and safety is likely under-counted. The registry's stated reason is itself an imperfect reference, since a stated business reason can hide a failed readout. Stops with a stated reason are probably also easier to trace, so accuracy on the unexplained stops is likely lower. One independent check holds: of programs traced to an acquisition, merger, lost funding or closure, 62% had a sponsor that started no trial afterwards, against 25% of those traced to efficacy.

**Subcauses.** Each cause has one list of subcauses, ordered so that where more than one applies the first listed wins, with "other" for a specific reason no listed subcause covers and "not stated" where the sources say no more than the cause. A first pass, without web search, read each safety, sponsor-decision, operational and positive-readout stop's stated reason or traced source, named the subcause it states or directly implies, and named the cause the text itself gives. Where that differs, the stop moves to the text's cause: to efficacy, safety or a positive readout; from operational to a sponsor decision when the money ran out; to "did not actually stop" when development went on or the FDA approved the drug; and, for a positive readout, to "not a development program" when no one was developing the drug for the disease. A safety stop never becomes a positive readout. A second pass searched the web for every stop the first left without a subcause, chose from the same list and checked the cause the same way; it marks a subcause *stated* where a source says it and *likely* where the sources make it probable without saying so. Two independent runs of the first pass over a seeded sample of 150 stops agreed on 85% or more of each cause's stops (Cohen's κ 0.67 to 0.92). A stop with no traced cause is described by what happened next, from the registry: whether its sponsor started any later trial, and whether the drug was approved or continued in another disease.

**Stops that did not stop.** For every stop moved to "did not actually stop", a further pass with web search, ClinicalTrials.gov included, found the furthest the program got afterwards: FDA approval for the disease, a later-phase trial started anywhere, development still under way in the same phase (a trial, a licensing deal or a filing), or no evidence that it went on, each with its date and sources. Section 1's rates count a program whose later-phase trial started by the snapshot as advancing, one whose development went on within 24 months of the snapshot as still running, and one with no such evidence as stopped; programs that were never development programs leave the cohort. Approvals this pass reports count only as development going on: a review of all 19 found device approvals, approvals of another drug and approvals for a different indication among them, so approvals come only from the audited approval judgement. Of the 2008–2019 phase entries this moves 186 to advancing and 89 to still running, and removes 135.

**Classifying efficacy failures.** The cohort is every Phase 2 and 3 program that entered in 2008–2019 and stopped for efficacy or for PK, dose or formulation: as the registry records it (1,549 efficacy, 18 PK), or as traced with a source from the stops the registry does not explain (650 efficacy, 24 PK). An exposure failure is the same biology as a failure to engage, so PK stops are broken down here rather than counted apart. For each of the 2,241 programs, an LLM read an evidence bundle: the failed trial's record, posted results and papers, the drug's other trials and their outcomes, results posted by its Phase 1 trials, its FDA approvals, other drugs on the same target in the same or a related disease, and PubMed abstracts on the drug's human pharmacology and on the drug in that disease. It judged, for humans and at the doses tested, the three pillars of [Morgan et al. 2012](https://doi.org/10.1016/j.drudis.2011.12.020): exposure at the site of action, binding or engagement of the target, and the expected pathway effect. Engagement could also be inferred when the drug worked in another disease through the same target and tissue compartment at a comparable dose. It then said why efficacy failed, using only the bundle and citing the sources it used. The categories and checks were fixed before any program was labelled. Where the bundle held no human evidence of engagement (39% of programs), a second pass, added after the first results, gave the same model the same bundle and the web: it searched full-text papers, conference reports, FDA and EMA reviews and company releases for human pharmacology, and could cite only pages its own searches returned. It decided 204 of the 881 programs it searched; the figures below use those labels.

**What the labels show.** Outside oncology, 18% of Phase 2 and 3 efficacy failures where engagement is known were not engaged. Another 296 programs recorded as efficacy stops were not failed efficacy tests (a met endpoint, a missed non-inferiority margin, a business stop, or toxicity, on- or off-target); they are counted under their traced cause and left out of the breakdown. Examples of the two kinds:

* *Engaged, no benefit.* Venglustat cut glucosylceramide in the cerebrospinal fluid of people with *GBA1* Parkinson's disease by about 73% at the top dose ([Peterschmitt 2022](https://doi.org/10.3233/JPD-212714)), and over a year their motor scores worsened by 7.3 points on drug against 4.7 on placebo ([MOVES-PD](https://doi.org/10.1016/S1474-4422(23)00205-3)). CSL112, plasma-derived apolipoprotein A1 that raises cholesterol efflux capacity, did not reduce myocardial infarction, stroke or cardiovascular death at 90 days in 18,219 patients after myocardial infarction (hazard ratio 0.93, 0.81–1.05; [AEGIS-II](https://doi.org/10.1056/NEJMoa2400969)).
* *Not engaged.* PF-06687234, an IL-10 fusion protein added to infliximab for ulcerative colitis, was stopped for futility, and was detected, at low concentration, in only one colon tissue sample: the drug may never have reached the inflamed mucosa at a useful level ([Ther Adv Gastroenterol 2026](https://doi.org/10.1177/17562848251410784)).

**Phase 1.** Phase 1 trials mostly test safety, dose and exposure, often in healthy volunteers, so an efficacy or exposure stop there is usually an early patient cohort or a dose-finding readout. The same labels were applied to the 398 Phase 1 programs entering 2008–2019 that stopped for efficacy or exposure. Where engagement is known (248 programs), 37% (31%–44%) were not engaged; 37% have no engagement evidence either way.

Variants of the not-engaged share:

| Variant | Programs | Mechanism tested | Not engaged, of tested (95% CI) | No engagement data |
| :---- | :---- | :---- | :---- | :---- |
| All (Phase 2 and 3) | 2,241 | 1,317 | 19% (17–21) | 35% |
| Phase 2 | 1,745 | 1,017 | 20% (17–22) | 36% |
| Phase 3 | 496 | 300 | 17% (13–22) | 30% |
| Efficacy recorded in the registry | 1,549 | 971 | 18% (16–21) | 30% |
| Traced from unexplained stops | 674 | 334 | 21% (16–25) | 45% |
| Outside oncology | 1,666 | 913 | 18% (16–21) | 37% |
| Oncology | 575 | 404 | 21% (16–26) | 26% |
| Sponsor-stated efficacy reason | 371 | 254 | 22% (17–29) | 29% |
| Primary endpoint missed | 1,178 | 717 | 17% (14–20) | 30% |
| Direct pillar evidence only (inferred engagement counted as unknown) | 2,241 | 983 | 26% (22–29) | 49% |
| Engaged only if shown before the index trial | 2,241 | 819 | 31% (27–35) | 58% |
| One program per entity | 1,658 | 913 | 21% (18–23) | 38% |
| High or medium confidence | 1,424 | 967 | 14% (12–16) | 26% |
| Bundle only (before the web search) | 2,241 | 1,066 | 21% (18–23) | 39% |
| Entries 2015-2025 | 1,361 | 776 | 17% (14–20) | 34% |
| All traced entries 2008-2025 | 2,699 | 1,561 | 18% (16–20) | 35% |

**Checks.** A second model, given the same bundles and asked the pillar questions one at a time before choosing a category, relabelled a seeded random sample of 150 programs (139 with a validated label from both): it agreed on the not-engaged / engaged / other split for 78% (κ = 0.61) and on whether the target was engaged for 87%. Separately, agents with web access researched a seeded random sample of 66 programs from scratch (publications, conference reports, company releases), without seeing our labels (61 also have one of ours): they agreed on the three-way split for 77% (κ = 0.59) and on the group for 78% of the programs our labelling decided; they never called engaged a program our labelling called not engaged, or the reverse (0 contradictions). Of the 16 adjudicated programs whose bundle held no engagement data, the web search and the outside researchers both decided 3 and agreed on 33% of them; the search never decided one the researchers could not, and the researchers decided 3 that the search left open (1 of them not engaged). On their own, they found 4 failures to engage among 33 programs whose mechanism they could judge (12%). The pre-registered construct checks, on data the labels do not use, point one way or nowhere. Programs whose exposure or engagement was shown too low had germline genetic support for the disease more often than those engaged without benefit (15% against 7%, p = 0.01, 131 programs shown not engaged), as expected if engaged failures more often test a target the disease does not depend on. The two groups did not differ in whether other drugs on their target failed (58% against 56%) or advanced (50% against 48%) in the disease. A check added after the plan asked whether drugs that failed to engage were simply weaker, using the drug's potency at its primary target from laboratory assays published by the year before phase entry (ChEMBL; Section 2 describes the measurements). The data do not show it: 17% of programs shown not engaged and 23% of those engaged without benefit had such a measurement; among them the median best potency was 7.96 against 8.33 on the negative-log scale (p = 0.17, Mann–Whitney), and 89% against 89% reached 100 nM or better (p = 1.00). Only 19 not-engaged programs had a measurement, so a modest difference could be missed; but most of the drugs with a measurement that failed to engage in patients had been potent in the assay, which points to exposure, dose or tissue access rather than a weak molecule.

**What the registry records.** Each suspended program takes one reason from the industry trials of the phase it stopped in, in this order: an efficacy reason stated by the sponsor, a primary endpoint missed in posted or published results, a safety reason stated by the sponsor, a pharmacokinetic or formulation problem, an explicit business or strategic reason, a bare "sponsor decision", an enrollment, operational or regulatory reason, a primary endpoint met (or early success stated) without advancement, another stated reason, a mixed primary endpoint with no stated reason, posted results with no stated reason or readable endpoint, and finally neither a reason nor a result. An excess of adverse events in posted results does not make a stop a safety stop: it is not the reason the sponsor gave, and a stop with no stated reason is traced instead (above).

| Reason | Phase 1 | Phase 2 | Phase 3 |
| :---- | :---- | :---- | :---- |
| PK, dose or formulation | 1% (37) | 0% (18) | 0% (1) |
| business or strategic (explicit) | 9% (247) | 5% (223) | 4% (47) |
| completed, no results posted, no reason stated | 56% (1,603) | 27% (1,155) | 21% (249) |
| efficacy: primary endpoint not met | 0% (9) | 22% (952) | 23% (267) |
| efficacy: stated | 2% (65) | 6% (237) | 12% (136) |
| enrollment, operational or regulatory | 2% (71) | 5% (226) | 5% (60) |
| other stated reason | 0% (13) | 0% (21) | 1% (8) |
| positive readout, not advanced | 0% (11) | 7% (313) | 18% (208) |
| results posted, mixed primary endpoint | 0% (0) | 3% (110) | 2% (23) |
| results posted, no reason stated, endpoint not assessable | 13% (375) | 12% (513) | 4% (43) |
| safety | 2% (66) | 1% (51) | 2% (18) |
| sponsor decision, unspecified | 3% (81) | 3% (115) | 2% (18) |
| stopped, no reason stated | 9% (262) | 9% (373) | 9% (101) |

![Phase 1, 2 and 3 stops among 2008–2019 entries, excluding records that were not stops (development continued, or not a development program): the cause the ClinicalTrials.gov reason gives (efficacy and PK, dose or formulation as efficacy or exposure; business and bare sponsor decisions as sponsor decision; other stated reasons and no reason as unknown), and the cause after tracing, counting likely causes](report/output/figures/stop_causes_registered_vs_traced.png)

The registry rarely says why a program stopped. In Phase 1, 66% of stopped programs left neither a stated reason nor a result, which is expected: Phase 1 trials seldom post results and companies seldom explain pausing early assets. In Phase 2 and Phase 3 the share without a reason falls to 35% and 30%. Efficacy is the recorded reason for 28% of programs that stopped in Phase 2 and 34% of those that stopped in Phase 3: the sponsor said so, or the posted or published primary endpoint was missed. Safety accounts for 1% and 2%: among Phase 2 and Phase 3 stops with an efficacy or safety reason, safety is 4% and 4%, against about 32% in Harrison (2016), whose 2013–2015 failures with a disclosed reason were 24% safety and 52% efficacy. Either registry records under-report safety stops, or company disclosures over-represent them.

At the level of individual trials, the 4,431 industry trials started in 2008–2019 that stopped early or were withdrawn with a reason give: an explicit business, portfolio or competitive reason 27%, a bare "sponsor decision" 13%, efficacy 18%, enrollment or operations 19% and safety 7%. A "sponsor decision" with no reason may or may not hide an efficacy result, and the record cannot tell. No study has measured how often a stated business reason hides an efficacy or safety failure. Where a registry gives a reason it mostly agrees with the trial's publication (53 of 57 in [Alturki et al. 2017](https://doi.org/10.1016/j.jclinepi.2016.08.011)); the usual gap is a missing reason. Analysts who also read company filings, press releases and regulator records attribute 57% of drug failures in pivotal trials to efficacy, 17% to safety and 22% to commercial reasons ([Hwang et al. 2016](https://doi.org/10.1001/jamainternmed.2016.6008)), so the efficacy and safety shares here are a floor.

Finally, 18% of Phase 3 programs that stopped short of FDA approval had met their primary endpoint. In a sample we read, most of them were approved outside the US (Japan, China, Korea, Russia) or received a complete response letter from the FDA: a positive Phase 3 readout is necessary but not sufficient for US approval.



### How the evidence is scored and modelled

**Evidence.** Each program's primary targets are resolved by an LLM from the entity's mechanism records and trial descriptions. Each program is scored for the evidence its targets had **for the program's disease** in Open Targets Platform 26.09, **as of the year before the program entered the phase**. Evidence counts for the program's disease when its disease is the same MONDO term, a subtype of it, or similar to it (Lin similarity ≥ 0.8, the criterion Minikel et al. used). Each evidence item is dated by when it became known (ClinVar records by their creation rather than their latest review, IMPC knockouts by their first data release, Project Score screens by the first Open Targets release that listed them), and a program has an evidence line when an item of it was known by the year before entry, so evidence is taken as it stood before phase entry, not as it stands today. Every part of the report scores evidence this one way, from the same dated facts. A line that applies only to some programs (tumour genetics to cancers, the drug's potency to small molecules) is compared only among them.

Evidence lines:

* **Human germline genetics:** GWAS credible sets (with locus-to-gene scores), gene burden tests, ClinVar, Genomics England PanelApp, Orphanet, Gene2Phenotype, ClinGen and UniProt; split into GWAS and rare-variant/Mendelian sources.
* **Tumour genetics** (genes recurrently mutated in the cancer): COSMIC Cancer Gene Census, IntOGen and ClinVar somatic.
* **Mouse genetics:** Open Targets' mouse evidence, mice with the target gene knocked out or mutated, both IMPC high-throughput knockouts and literature-curated MGI lines, matched to the disease by phenotype (PhenoDigm). It records the gene's effect in mice, not any drug tested in them. The Phase 2 analysis uses the same evidence, split into those two sources. **Human diseased tissue:** the target's RNA level in diseased against normal tissue (Expression Atlas). **Curated disease mechanisms:** Reactome.
* **Cell dependency before entry** (oncology entries from 2015): genome-wide RNAi (DEMETER2: Achilles, Project DRIVE, Marcotte) and CRISPR (Avana) screens of cancer cell lines, each line dated by its first public release; the target counts when the tumour type's lines depend on it (Kinds of evidence, below).
* **Cell screens:** genome-wide CRISPR screens, which switch off (or, in neurons, also switch on) each gene in turn in cultured human cells and record whether the cells grow or change. They are functional genomics, not compound assays: they show the cells depend on the gene, not that any molecule works. *Cancer cell lines* come from Project Score (Wellcome Sanger Institute; 324 lines in [Behan et al. 2019](https://doi.org/10.1038/s41586-019-1103-9), extended in [Pacini et al. 2024](https://pubmed.ncbi.nlm.nih.gov/38215750/)), which names a gene a priority target for a cancer type when knocking it out stops the growth of that type's lines, scoring it higher when the dependency is strong, shared across the type's lines and tied to a genomic marker. *Neurons* come from CRISPRbrain, screens in neurons and microglia made from human stem cells that record survival or a cell phenotype.
* **Safety risk of the target**, properties of the target rather than evidence for the disease: essential in most cell lines (on the latest yearly DepMap common-essential list from before phase entry; DepMap first published such a list in 2019, so earlier entrants are never flagged) and intolerant of loss of function (gnomAD v4.1 LOEUF < 0.35, from the current release).
* **The molecule**, assays of the drug itself rather than evidence for the disease, from ChEMBL, EMBL-EBI's database of bioactivity measurements that curators extract from journal papers and patents, plus screening datasets deposited directly. Each measurement is a concentration at which the drug has half its maximal effect (IC50 when it inhibits, EC50 when it activates, AC50 or "potency" in screens) or an affinity constant (Ki, Kd, Kb), converted to pChEMBL, the negative log of the molar value (7 is 100 nM, 8 is 10 nM, higher is more potent). A *binding* assay measures how tightly the drug holds its target; a *functional* assay measures what it does to the target's activity. A *biochemical* assay uses purified protein or membranes; a *cell-based* assay measures the drug acting on its target in living cells, such as a calcium or cAMP readout for a receptor. Every form of the drug (salts and the parent compound) is pooled, values ChEMBL flags as doubtful or as repeat citations are dropped, and each measurement counts from the year of the paper, patent or dataset that reported it, so only measurements published by the year before phase entry are used. A target's potency is the median of its measurements of one kind (Ki, IC50, ...), and the drug's best potency is the highest of these medians at its primary targets (a protein complex or family containing a primary target counts). The lines: any measurement at a primary target; best potency 100 nM or better; 10 nM or better; functional potency measured in cells; and at least 100-fold selectivity, the best potency at a primary target at least 2 log units above the best at any other single human protein measured (programs with no off-target measurement do not count as selective). These describe the molecule, not whether the target matters in the disease, and programs of drugs already approved or long studied carry many more published measurements, so the joint model's adjustment for novelty matters here.

Each entity is matched to its ChEMBL molecules by the first of three routes that succeeds: the ChEMBL id recorded for one of its intervention names; the standard InChIKey of its UNII substance equal to a ChEMBL compound's; or an official, common or code name registered for its UNII equal, ignoring case and punctuation, to the preferred name or a synonym of exactly one ChEMBL molecule (a name two molecules share is not used). 7,376 of the 17,751 entities with a development program matched. A hand check of 12 randomly chosen name matches against ChEMBL's records found 12 correct (for example agatolimod sodium to agatolimod, ergoloid mesylates to ergoloid). Matched antibodies and proteins still carry almost no potency measurements at their targets: ChEMBL curates potency mostly from small-molecule chemistry.

| Modality | Entities | By a ChEMBL id of one of its names | By its UNII structure (InChIKey) | By a registered UNII name | Not matched |
| :---- | :---- | :---- | :---- | :---- | :---- |
| Small molecule | 8,824 | 2,309 | 2,457 | 215 | 3,843 |
| Vaccine | 1,731 | 37 | 0 | 60 | 1,634 |
| Monoclonal antibody | 1,713 | 543 | 0 | 293 | 877 |
| Protein | 869 | 234 | 1 | 194 | 440 |
| Other cell therapy | 713 | 7 | 0 | 56 | 650 |
| Peptide | 575 | 112 | 58 | 104 | 301 |
| Multispecific antibody | 567 | 41 | 0 | 105 | 421 |
| Antibody–drug conjugate | 557 | 71 | 0 | 76 | 410 |
| Other | 557 | 9 | 4 | 80 | 464 |
| Gene therapy | 452 | 15 | 0 | 67 | 370 |
| CAR-T | 418 | 7 | 0 | 23 | 388 |
| siRNA / RNAi | 193 | 16 | 0 | 20 | 157 |
| Antisense oligonucleotide | 177 | 33 | 0 | 43 | 101 |
| Radioligand | 166 | 15 | 8 | 22 | 121 |
| Microbiome or live biotherapeutic | 129 | 1 | 0 | 5 | 123 |
| Other oligonucleotide | 70 | 15 | 0 | 17 | 38 |
| mRNA (non-vaccine) | 40 | 0 | 0 | 3 | 37 |

Sources that encode clinical outcomes or literature co-mention (ChEMBL clinical precedence, Europe PMC) are not used.

**Relative success.** The 95% intervals resample primary-target sets (an entity's primary targets taken together), since programs on the same targets are not independent.

**Programs rather than target–indication pairs.** The unit is the program, one drug for one disease, because a drug is what is registered, stops for a cause, is approved and is measured in the laboratory. Minikel et al. count target–indication pairs instead: a pair's highest phase is the furthest any drug on the target got in the disease, and a pair still in a phase counts as not advancing. Counted that way, with genetic evidence as it stands today as they take it, our programs give a relative success of 2.77× (2.19–3.48) over 6,662 pairs, close to their 2.6×; with the evidence as of entry it is 3.86× (3.01–4.89). Pairs raise the estimate because a pair with genetic support carries more drugs (1.87 programs against 1.27) and succeeds when any of them does, so its failed drugs drop out; evidence found after entry lowers it (on programs, 2.08× against 2.72× as of entry). The program estimate agrees with theirs because the two differences offset, not because the unit makes no difference.

**By disease area.** The 15 disease areas are pooled into six groups so that each holds enough programs with an evidence line: oncology; immunology and inflammation (autoimmune, allergy, respiratory, gastroenterology); neuroscience (neurology, psychiatry); cardiometabolic and endocrine (cardiovascular, metabolic, endocrine); hematology; and every other area. Relative success within a group is estimated as for all programs, and left blank where fewer than 100 programs in the group carry the line. Whether a line's effect differs between groups is a joint Wald test of its interaction with the group in a modified Poisson model of advancing from Phase 2, adjusted for modality, novelty and entry period, with standard errors clustered by primary-target set; groups with fewer than 20 resolved Phase 2 programs carrying the line are left out of that test.

**Adjusted relative risks.** The joint table comes from one modified Poisson model per phase containing every evidence line together with disease area, modality, entity novelty and entry period, with standard errors clustered by primary-target set.

**Prediction.** Programs entering Phase 1 in 2008–2016 were followed for ten years, the one analysis outside the report's 2008–2019 window, since approval often takes longer than the six years every 2008–2019 entrant has had, with the Open Targets evidence lines and novelty taken as of entry (loss-of-function constraint comes from the current gnomAD release). Logistic models were fitted on disease area, modality, novelty and entry year alone, and with the evidence lines added. Performance is measured on held-out primary-target sets (out-of-fold predictions averaged over 20 repetitions of 5-fold cross-validation grouped by primary-target set and stratified by outcome; a single split moves the AUC by several points) and on a temporal split (trained on 2008–2012 entries, tested on later ones). Following 2008–2019 entrants for six years instead (4,468 programs, only 104 approved within the horizon) gives a held-out AUC of 0.610 without the evidence lines and 0.640 with them: a larger but still modest gain, carried by human genetics. In the line-removal table, human genetics means GWAS and rare-variant evidence removed together; lines carried by fewer than 100 programs are not modelled; intervals are a paired bootstrap over target sets.


### How target origins were labelled and tested

**Labelling.** Each target–disease pair is a drug's primary target gene and the program's disease, dated by the pair's first Phase 2 or 3 entry; 5,412 pairs were first tested in 2008–2019. Entries come from ClinicalTrials.gov and, from 2013, from China's drug-trial registry, where every trial under a Chinese drug application is registered: an industry Phase 2 or 3 trial there of a drug acting on the disease through the target enters its pair, with the drug, its targets and the disease read from the registration by an LLM. 741 labelled pairs have such a trial, and 329 of them (175 targets) have no development program on ClinicalTrials.gov. For each, PubMed and Europe PMC were searched for records naming the gene and the disease and published before the entry year. An LLM read the earliest and latest of them, and could search the web under the same date rule, and named what first proposed the target for the disease, from the kinds of evidence of the shared list (Definitions in the Appendix detail tab), with a quote and a source dated before entry. It graded its answer as stated by the source, inferred from a pattern of sources, or unsettled. Two checker models then verified each graded label: that the quote is in the source, that the source is dated before entry, and that the quote supports the origin. Dated facts such as a drug's approval for another disease were checked in code against the FDA records, not by a model. Pairs the labelling model refused to answer on every pass were labelled by a second model (Claude Sonnet 5) under the same prompt and checks. A label either checker rejected became unclear; one the two checkers disagreed on was disputed, and was settled by one further reading of the cited text alone, without search. The result: 4,126 pairs with a settled origin, 1,242 unclear, 28 still disputed, and 16 for which labelling never returned a valid answer. Before the full run, two sets of pairs were labelled again by independent blind readings from the same records; agreement on the origin was Cohen's κ 0.65 and 0.69 (47 and 48 pairs).

**Counting by drug group.** The origin counts, their shares and the charts count targets, not pairs: within each disease, the genes one drug acting on the disease carries as primary targets are one target, so a receptor complex, a multi-kinase inhibitor's kinases or the chains of a bispecific count once. 5,412 pairs make 3,243 targets, 957 of them of more than one gene (the largest 16). A target takes the earliest settled origin among its pairs, else unclear, disputed or unanswered in that order. The registered test keeps its entry rule; with entries taking their target's origin instead, so fewer multi-target entries are mixed, genetics-first programs reached approval 1.34 times as often as programs of every other settled route (0.99–1.80). That is weaker than the registered rule's 1.96, and the grouping rule is the likely reason: the earliest origin of a multi-gene target is often an old genetic link to one of its genes, so multi-target drugs, which more often fail, move into the genetics group. It is reported as a description of how much the count depends on the unit, not as a test.

**The registered test (O1).** Registered before it was run: among Phase 2 and 3 entries of 2008–2019 developed in the US (5,864 entries, 645 stops where the target was not causal), entries whose origin is an observational biomarker or a diseased-tissue change stop because the target was not causal more often than entries whose origin is human genetics; each of the two exposed origins is also compared alone. Only origins a stated or pattern label settles enter the comparison. The outcome is a stop in the "target not causal" failure mode of Section 1, per entry. The risk ratio comes from a modified Poisson model adjusted for disease area, modality, entry period, novelty and phase, with intervals clustered by the entry's set of primary targets, as for the other stop analyses. Phase 1 entries are left out, because no Phase 1 stop has the target's later record that the failure mode is read from.

**Which entries enter.** An entry's pairs are each of its primary targets with its disease. An entry takes an origin only when all its pairs share one: of 1,300 entries with more than one primary target, 300 do, 462 have pairs with different origins and 325 have a pair without a label; these are left out. Drugs acting on a pathogen have no human target and no pair (357 entries); infectious-disease entries whose drug acts on a human target enter as any other (25). Entries with no single human target (714), whose target was already validated for the disease by an approved drug at entry (511), or whose pairs were never labelled (211 without a pair, 961 first tested before 2008 or unlabelled) are left out too.

**An earlier drug as origin.** An entry whose target was first proposed by a drug approved for another disease is reported alone, compared with the other routes on approval only, and left out of every group a not-causal comparison draws on. That approval is itself the record the failure mode reads: a target that worked only in another disease is "not causal" for this one. Of its 220 entries, 35 stopped as not causal, 25 of them because the target had worked only elsewhere.

**Sensitivity and descriptive analyses.** The registered sensitivities add the unclear origins, and then also the disputed and unanswered ones, to each compared group in turn; keep Phase 2 entries only; and admit labels whose source was dated in or after the entry year (29 labels, moving 19 entries). Two descriptive outcomes, not registered, replace the failure mode: a stop whose own sources call the target not causal (188 stops, against 645 by the failure mode), and a stop whose target never worked in this disease, whatever the failure mode (618). A third descriptive comparison sets each route against every other settled origin, pooling human and tumour genetics as one route, for two outcomes: approval of the program for its disease, and a stop because the target was not causal. Its risk ratios are unadjusted, from the same modified Poisson model with only the route in it and intervals clustered by primary-target set; as a robustness check the comparison is repeated adjusted as the registered test is, for disease area, modality, entry period, novelty and phase, and how the genetic routes' entries and those of every other settled route spread over those covariates is tabulated below. A circularity check, not registered, repeats the registered contrasts and the route comparison among entries whose target had no FDA-approved drug for any disease at entry (3,143 entries, 371 not-causal stops): there no origin can carry the approval for another disease that the not-causal rule reads. Biomarker or tissue against genetics gives 1.34 (0.69–2.63), and genetics as a route is approved 1.84 times as often (1.28–2.63). Risk ratios with 95% intervals; "of entries" counts the O1 groups' not-causal stops and entries.

| Analysis | Kind | Biomarker or tissue: stops of entries | Human genetics: stops of entries | Biomarker or tissue vs genetics | Biomarker alone | Tissue alone |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| As registered | registered | 130 of 780 | 12 of 174 | 1.45 (0.77–2.74) | 1.24 (0.57–2.70) | 1.79 (0.91–3.55) |
| Unclear origins added to the biomarker or tissue group | registered | 186 of 1,118 | 12 of 174 | 1.44 (0.77–2.71) | 1.27 (0.67–2.42) | 1.45 (0.77–2.74) |
| Unclear origins added to the human genetics group | registered | 130 of 780 | 68 of 512 | 1.15 (0.83–1.60) | 1.13 (0.66–1.91) | 1.17 (0.82–1.65) |
| Unclear, disputed and unanswered origins added to the biomarker or tissue group | registered | 188 of 1,133 | 12 of 174 | 1.48 (0.78–2.80) | 1.34 (0.69–2.58) | 1.49 (0.78–2.83) |
| Unclear, disputed and unanswered origins added to the human genetics group | registered | 130 of 780 | 70 of 527 | 1.15 (0.83–1.60) | 1.16 (0.69–1.97) | 1.16 (0.81–1.65) |
| Phase 2 entries only | registered | 107 of 598 | 10 of 118 | 1.54 (0.79–3.03) | 0.98 (0.45–2.13) | 1.85 (0.91–3.73) |
| Labels from sources of any date, including those dated in or after the entry year | registered | 132 of 782 | 12 of 174 | 1.47 (0.78–2.76) | 1.28 (0.60–2.73) | 1.81 (0.92–3.56) |
| Targets with no approved drug for any disease at entry | circularity check | 83 of 501 | 9 of 125 | 1.34 (0.69–2.63) | 1.04 (0.44–2.44) | 1.67 (0.83–3.38) |
| Outcome: the stop's own sources call the target not causal | descriptive | 30 of 780 | 4 of 174 | 0.85 (0.27–2.71) | 1.23 (0.11–13.97) | 1.03 (0.31–3.40) |
| Outcome: the target never worked in this disease, whatever the failure mode | descriptive | 139 of 780 | 11 of 174 | 1.78 (0.89–3.55) | 1.43 (0.66–3.09) | 2.27 (1.08–4.78) |

*Entries of the genetic routes and of every other settled route they are compared with, by the covariates the robustness check adjusts for: the share of each column's entries in each level.*

| Covariate | Level | Genetics, human or tumour | Human genetics | Tumour genetics | Every other settled route |
| :---- | :---- | :---- | :---- | :---- | :---- |
| Disease area | allergy | 0% | 0% | 0% | 1% |
| Disease area | autoimmune | 8% | 11% | 0% | 12% |
| Disease area | cardiovascular | 5% | 6% | 0% | 3% |
| Disease area | endocrine | 1% | 1% | 0% | 3% |
| Disease area | gastroenterology | 0% | 1% | 0% | 4% |
| Disease area | hematology | 9% | 12% | 0% | 2% |
| Disease area | infectious disease | 0% | 0% | 0% | 1% |
| Disease area | metabolic | 14% | 18% | 0% | 3% |
| Disease area | neurology | 13% | 17% | 0% | 10% |
| Disease area | oncology | 24% | 0% | 100% | 37% |
| Disease area | ophthalmology | 13% | 17% | 0% | 6% |
| Disease area | other | 9% | 11% | 0% | 9% |
| Disease area | psychiatry | 3% | 5% | 0% | 4% |
| Disease area | respiratory | 0% | 1% | 0% | 4% |
| Disease area | urology | 0% | 0% | 0% | 1% |
| Modality | antibody drug conjugate | 0% | 0% | 0% | 2% |
| Modality | antisense oligonucleotide | 7% | 10% | 0% | 1% |
| Modality | CAR-T | 0% | 0% | 0% | 1% |
| Modality | gene therapy | 13% | 16% | 4% | 2% |
| Modality | microbiome or live biotherapeutic | 0% | 0% | 0% | 0% |
| Modality | monoclonal antibody | 17% | 19% | 11% | 31% |
| Modality | mRNA | 0% | 0% | 0% | 0% |
| Modality | multispecific antibody | 0% | 0% | 0% | 0% |
| Modality | other | 0% | 0% | 0% | 0% |
| Modality | other cell therapy | 5% | 7% | 0% | 1% |
| Modality | other oligonucleotide | 0% | 0% | 2% | 1% |
| Modality | peptide | 2% | 3% | 0% | 4% |
| Modality | protein | 12% | 16% | 0% | 6% |
| Modality | radioligand | 0% | 0% | 0% | 0% |
| Modality | siRNA or RNAi | 3% | 3% | 2% | 1% |
| Modality | small molecule | 40% | 26% | 82% | 50% |
| Entry period | 2008-11 | 15% | 17% | 7% | 25% |
| Entry period | 2012-15 | 34% | 28% | 54% | 31% |
| Entry period | 2016-19 | 51% | 55% | 39% | 45% |
| Phase | Phase 2 | 70% | 68% | 77% | 76% |
| Phase | Phase 3 | 30% | 32% | 23% | 24% |
| New drug (no FDA approval before entry) | no | 4% | 4% | 4% | 19% |
| New drug (no FDA approval before entry) | yes | 96% | 96% | 96% | 81% |
| All | entries | 230 | 174 | 56 | 1,975 |


### What first proposed pathogen targets

Drugs and vaccines that act on a microbe or virus have no human target, so the target-origin analysis above leaves them out. A model named the pathogen molecules each such entity acts on (an enzyme, a protein an antibody binds, a vaccine antigen); others act on the organism as a whole (inactivated, live or whole-cell vaccines, phages, microbiome products) and have no target. The unit is the molecule, since in infection the disease is the organism the molecule belongs to: 192 pathogen molecules of infectious-disease programs were first tested in Phase 2 or 3 in 2008–2019. 50 already had an FDA-approved drug acting on them, which is recorded as their origin. A model with web search named what first proposed each of the others, citing only sources dated before its first trial, and a second model checked the quote, the year and the category; a label it did not support became unclear. Molecules the labelling model refused on every pass, mostly viral ones, were labelled by a second model (Claude Sonnet 5) under the same prompt and check. 167 molecules have a settled origin, 23 are unclear and 2 were never answered. These are counts of what proposed the targets, not a test; target selection in infectious disease, including how these molecules fared, is analysed on [its own page](https://claude.ai/artifact/QStFsf2thnkB4xSRSRCsTz).

| What first proposed the molecule | Molecules | Share of settled | Went on to an approval |
| :---- | :---- | :---- | :---- |
| An FDA-approved drug already acted on it | 50 | 29.9% | 44.0% |
| Protective immunity in people | 36 | 21.6% | 2.8% |
| Protection in an animal infection model | 35 | 21.0% | 5.7% |
| Unclear | 23 |  | 17.4% |
| A screen against the whole organism | 14 | 8.4% | 21.4% |
| The molecule's biochemistry or structure | 12 | 7.2% | 25.0% |
| Resistance or escape variants | 8 | 4.8% | 75.0% |
| A drug on the same molecule in another organism or market | 7 | 4.2% | 0.0% |
| The pathogen's genetics | 5 | 3.0% | 0.0% |
| Never answered | 2 |  | 0.0% |


### Can the evidence pick individual programs?

Programs that entered Phase 1 in 2008–2016 were followed for ten years (3,026 programs, 186 approved), and models were tested on targets they had not seen.

![Held-out AUC with and without the evidence lines, and the change in AUC when each line is removed: programs entering Phase 1 in 2008–2016, approval within 10 years](report/output/figures/prediction.png)

Disease area, modality, novelty and entry year alone give a held-out AUC of 0.601; adding the evidence lines raises it to 0.634 (0.585–0.687), and a split by entry year agrees. Human genetics carries the gain (removing it costs 0.025). This is consistent with the relative success: genetic support more than doubles the chance of approval for the 10% of programs that have it, but says nothing about the rest.


### Design of the Phase 2 analysis

* **Cohort and outcome.** Programs on a human protein target that entered Phase 2 from 2008-01-01 to 2019-12-31 (4,672 programs on 1,212 primary-target sets). Each has at least four years of follow-up before the 24-month inactivity cutoff, so the outcome needs no inferred suspension: a program *advanced* if a Phase 3 trial of its own started, or the FDA approved it for the disease, within four years of entering Phase 2 (16.4% did). The same is done for Phase 1 entrants (a negative control: genetics should matter little for safety and dosing studies) and Phase 3 entrants (approval within four years).
* **Evidence.** Every Open Targets 26.09 evidence row for the program's primary targets, each dated by the year it became known (ClinVar records by their creation, IMPC knockouts by their first data release, otherwise the row's own publication), frozen at the year before entry and matched to the program's disease on MONDO: the same term, a subtype, or Lin similarity ≥ 0.8 (*genetics for the disease*); a disease at Lin 0.5–0.8 only (*genetics for a related disease*); germline evidence only for unrelated diseases; or none. Evidence is split by family and strength (the best GWAS locus-to-gene score, ≥ 0.8, 0.5–0.8 or below; ClinVar pathogenic with multiple submitters or expert review, ClinGen or Gene2Phenotype definitive or strong, PanelApp green; mouse phenotype match in the top quartile), and mouse genetics is split into IMPC high-throughput knockouts and literature-curated MGI lines.
* **Regimes.** Oncology; *hereditary* (the disease is a MONDO hereditary disease and the target has curated Mendelian evidence for it); and every other disease (*non-oncology*, the regime of the headline hypothesis).
* **Models.** Modified Poisson regression (risk ratios) with standard errors clustered by primary-target set, adjusted for disease area, modality, entity novelty, entry period and target precedent (an FDA-approved entity on the target before entry). The seven confirmatory hypotheses are Holm-corrected together.
* **Trials.** Randomised industry Phase 2/3 trials started in 2008–2019 whose governing primary endpoint measures efficacy and whose result is readable (6,055 trials; an LLM classified each trial's governing primary endpoint from its registry entry and the drug's targets, without the drug's name). Outcome: primary endpoint not met (a mixed result counts as not met).

**Registered rule screen.** The plan tested fifteen rules on their own, each against all other programs, with a split of target sets in place of a correction for multiple testing. Because the rules overlap and the split halves the data, the body of the report groups them by kind of evidence instead (a change from the plan). The registered screen, as run: target sets were split 60/40 at random; a rule counts as *particularly predictive* when, on the discovery targets, its risk ratio's 90% bootstrap lower bound is above 1.3, and, on the held-out targets, its risk ratio is at least 1.2 with a one-sided 95% lower bound above 1, and it stays at least 1.2 without its most influential target.

| Rule applied at Phase 2 entry | Regime | Programs (targets) | Advanced | Share of all that advanced | Adjusted risk ratio (95% CI) | Risk ratio, discovery targets (90% CI) | Risk ratio, held-out targets (90% CI) | Meets the bar |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| Broken copies of the gene protect, and the drug blocks it | All | 0 (0) | – | 0% | – | – | – | not testable |
| Single-gene disease, and the drug restores the gene | Hereditary | 112 (53) | 31% | 76% | 1.85 (0.87–3.94) | 1.66 (0.97–3.36) | 1.54 (0.62–4.60) | no |
| Single-gene evidence for a common disease | Non-oncology | 132 (71) | 30% | 9% | 1.68 (1.22–2.33) | 1.99 (1.26–2.62) | 1.99 (0.94–3.17) | no |
| Common variants strongly linked to the gene | All | 64 (38) | 19% | 2% | 1.00 (0.61–1.63) | 1.04 (0.33–1.69) | 1.36 (0.48–2.30) | no |
| Both common and rare variants for the same disease | All | 32 (19) | 16% | 1% | 0.74 (0.37–1.49) | 0.98 (0.00–1.85) | 0.78 (0.00–2.02) | no |
| Mutation matches the drug, and the drug blocks the target | Oncology | 399 (88) | 23% | 33% | 1.53 (1.11–2.10) | 1.96 (1.47–2.74) | 1.18 (0.74–2.85) | no |
| Mouse knockout closely matching the disease | All | 23 (8) | 39% | 1% | – | – | 1.41 (0.00–2.43) | no |
| Mutant mice from published studies show the disease | All | 984 (435) | 23% | 29% | 1.52 (1.26–1.84) | 1.54 (1.25–1.87) | 1.57 (1.15–2.26) | no |
| Target more active in disease, and the drug blocks it | All | 254 (132) | 16% | 5% | 0.95 (0.65–1.39) | 0.83 (0.48–1.21) | 1.20 (0.69–1.87) | no |
| A curated pathway shows a disease mutation disrupting the target | All | 123 (44) | 22% | 4% | 1.21 (0.85–1.73) | 1.39 (0.95–1.92) | 1.21 (0.59–2.13) | no |
| Safety risk of the target, and the drug blocks it | All | 1,756 (427) | 16% | 37% | 1.02 (0.83–1.27) | 1.08 (0.88–1.30) | 0.79 (0.56–1.15) | no |
| A drug on the target already approved for a related disease | All | 1,384 (379) | 26% | 47% | 2.21 (1.81–2.69) | 2.04 (1.73–2.43) | 2.22 (1.81–2.65) | **predictive** |
| Broken copies of the gene protect, and the drug blocks it (added after the plan) | All | 56 (22) | 27% | 2% | 1.39 (0.82–2.34) | 1.75 (0.52–2.79) | 1.25 (0.32–2.29) | no |
| Genetics agrees with the drug's direction (added after the plan) | All | 281 (134) | 30% | 11% | 1.95 (1.48–2.58) | 1.84 (1.28–2.39) | 2.17 (1.48–3.12) | no |
| Mouse genetics agrees with the drug's direction (added after the plan) | All | 351 (163) | 25% | 12% | 1.58 (1.24–1.99) | 1.55 (1.17–2.02) | 1.75 (1.15–2.58) | no |

Of the registered rules only the benchmark met the bar (held-out risk ratio 2.22). Literature-curated mouse genetics, single-gene evidence for a common disease and a tumour mutation matching the drug each missed only on the discovery lower bound (1.25, 1.26 and 1.47, against 1.3), as did a germline mechanism concordant with the drug, added after the plan (held-out 2.17, discovery lower bound 1.28).

**Case studies.** An earlier version of this analysis, on 2015–2020 Phase 2 entries, checked 75 cases on 62 programs picked for the best-performing rules against registry records, filings, papers and FDA documents, one agent establishing the outcome without seeing the evidence and another checking the evidence without seeing the outcome. The recorded outcome was right for 58 of 62 programs (each error a program recorded as stopped that had advanced, through a Phase 3 registered under another condition, run only in China, or not linked to the program); the evidence claim held for 49 of 75 cases and partly for 19; and of the 30 programs that did not advance, 16 failed for reasons that test the evidence's biology. The report's case studies are now the historical cases in the main text.

**Checks on the genetics result.** Swapping each program's disease for another program's in the same disease area, 200 times, gives a median risk ratio for genetics for the disease of 1.42 against the observed 1.71 (95th percentile 1.72; p = 0.060). Much of the contrast with targets that have no germline genetics therefore reflects whether a target has been studied genetically at all; matching the disease adds to it, though the observed value sits at the edge of what shuffled diseases give. At Phase 1, where efficacy is rarely tested, the same contrast is 1.18 (1.01–1.38). Against all other programs rather than those with no germline genetics on the target, genetic support gives 1.60 outside oncology, and 1.48 (1.12–1.96) after adjusting for an approved drug on the target for a related disease; on targets with no approved drug at all, genetic support gives 1.72 (1.25–2.38, all disease areas). Leaving out the most influential target set (IL23A) gives 1.59. Leaving out each of the 5 largest target classes in turn gives 1.63 to 1.78; the lowest, without the "gpcr" class, has an interval of 1.06–2.49, so the estimate leans on that class.

**Who is in the cohort.** The cohort is Phase 2 programs with a disease and a single resolved human protein target. Left out are 393 programs with no disease (healthy-volunteer, basket or symptom trials; 8% advanced) and 1,310 without a single human protein target (9%), so the cohort's base rate is higher than it would be with them included.

**Each evidence family.**

* **Human genetics.** Mendelian and ClinVar evidence for the disease (1.98; top-tier curation 2.26) carries the signal; GWAS (1.34) points the same way but not clearly. Within GWAS, the locus-to-gene score did not grade it: the best score at 0.8 or above gives 1.00, 0.5–0.8 gives 1.07 and below 0.5 gives 1.99, each from a few dozen programs. Most GWAS rows in Open Targets are on measurement traits (LDL cholesterol, blood pressure, body-mass index) with no MONDO disease; they count as germline evidence on the target but cannot match a disease, so genetics for the disease is undercounted when it was found through a trait. Gene burden results start in 2019, too late for these cohorts.
* **Tumour genetics.** In oncology, a gene recurrently mutated in the cancer raised the chance of advancing (1.58, 1.15–2.18); requiring the mutation to match the drug did not sharpen it. Germline genetics for the tumour type was the stronger signal (2.18), carried by well-validated targets such as EGFR, ERBB2 and ESR1.
* **Mouse genetics.** Literature-curated (MGI) mutant mice resembling the disease gave 1.52 (1.26–1.84), and a top-quartile phenotype match 1.55. Each MGI model is dated by its first paper, and each knockout from the IMPC consortia by the first IMPC data release with calls for it (2015 at the earliest).
* **Human diseased tissue and curated mechanisms.** A change in the target's RNA level in diseased tissue carried nothing (1.03; outside oncology 0.59). A curated disease mechanism (Reactome) gave 1.21 from 123 programs, most of them in hereditary diseases, which Reactome curates.
* **Clinical precedent.** An FDA-approved drug on the target for a related disease (Lin similarity ≥ 0.5) was stronger than any broad kind of preclinical evidence (2.21) and was present for 47% of the programs that advanced.
* **Safety risk of the target.** Loss-of-function intolerance (1.01) and lethality of the mouse knockout (1.01) made no difference. Essentiality across cell lines could not be known before entry for any program in the window (above).

**What the evidence leaves out.** Of the 766 Phase 2 programs that advanced, 21% had germline genetics for the disease, 47% had any of the disease-specific evidence families, and 33% had neither such evidence nor an approved drug on the target for a related disease.

**Direction of effect.** A drug that lowers its target's function should help when loss of function protects against the disease or gain of function causes it, and harm or do nothing when loss of function causes it. Open Targets' direction fields cannot test this: they label each variant from its predicted consequence, so the few truncating ClinVar variants listed for PCSK9 in hypercholesterolaemia, MYH7 in hypertrophic cardiomyopathy or TTR in amyloidosis make these gain-of-function diseases read as loss of function; their many pathogenic missense variants carry no direction at all. We therefore had an LLM state, for every target and disease with germline evidence, without being told any drug, whether disease-causing variants lower or raise the gene's function, whether protective variants are known, and the year each was first shown for that disease. Where Gene2Phenotype records an absent gene product, the label was loss of function in 342 of 371 pairs and gain of function in 8. A spot check of an earlier version of the labels found somatic cancer mutations counted as germline and some years taken from another disease; the final prompt rules out both. Sponsors almost never develop against an established mechanism. Of the Phase 2 programs with genetic support, 281 acted in the direction the genetics favoured, 11 against it, and 174 had genetics without an established direction by entry. Concordant programs advanced at 30% and undirected ones at 28%: once there is genetic support, knowing its direction did not pick winners among the programs sponsors chose to run, and the discordant group is too small to show whether going against the genetics fails. Protective loss of function plus a drug that lowers function, the PCSK9 pattern, covered 56 Phase 2 programs on 22 targets, which advanced as often as others (1.39, 0.82–2.34). Mouse genetics was treated the same way: for each mutant mouse line, without the drug, whether it lowers or raises the gene's function and whether its phenotypes resemble the disease or its opposite. A model pointing the drug's way (a knockout protected from the disease, for an inhibitor) gave 1.60 (1.26–2.04) against programs with no oriented model, a model pointing the other way 1.21, and nothing once genetic support is accounted for (1.26). Among Phase 3 programs a concordant model went with approval within four years (1.49, 1.02–2.18), one of many comparisons made after the plan.

**Endpoints at the program level.** At the program level, classifying each Phase 2 program by the endpoint of its first randomised Phase 2 efficacy trial (started within a year of entry and before it advanced), genetic support gives 2.35 (1.58–3.48; 652 programs) where that endpoint was proximal and 1.25 (0.74–2.11; 1,259) where it was intermediate; distal-endpoint and oncology programs had too few genetically supported targets to estimate. The endpoint classifier read each trial's registered primary outcomes and the targets of its investigational drug, but not the drug's name. In an audit of 43 trials stratified by class, it picked the governing outcome correctly in 43 and the class in 43. Knowing the targets, it counts target engagement only for the drug's own target; not knowing the drug, it cannot apply rules that depend on its class, such as FEV1 counting as a regulatory surrogate only for bronchodilators. Trials still in follow-up that have posted results have no outcome label yet and are not counted (101, against 6,055 in the analysis).

**Sponsor and readout.** A program's sponsor is the lead sponsor of its first industry Phase 2 trial, resolved by an LLM to the company it names and that company's corporate parent in the years its Phase 2 trials started, so a subsidiary counts with its parent and a later acquisition does not reach back (0.3% of programs unresolved). Sponsor size is the number of programs the company took into Phase 2 in 2008–2019, in three tiers: the 20 largest, the next 80 and the rest. "Compared with itself" gives each of the 24 sponsors with at least 30 Phase 2 programs (41% of programs) its own baseline and pools the rest by tier. A program's readout is the primary result (a mixed result counts as missed) of its first randomised industry Phase 2 efficacy trial that started within a year of entry and before the program advanced, the same trial as the endpoint analysis; 32% of Phase 2 programs have one. Models are otherwise this analysis's: modified Poisson, errors clustered by primary-target set, adjusted for disease area, modality, period, novelty and precedent.


### By endpoint

![Randomised industry Phase 2/3 efficacy trials started 2008–2019, by primary endpoint](report/output/figures/s3_endpoints.png)

Across 6,055 randomised industry efficacy trials, 45% missed their governing primary endpoint. Regulatory surrogates were missed least (21%); outside oncology, exploratory biomarkers (68%) and clinician-rated scales (50%) were missed most, and oncology's response and survival endpoints as often.

Genetic support for the disease did not measurably change the chance of missing any class of endpoint. For regulatory surrogates the risk ratio is 0.51 (0.26–0.99) in trials with registry-posted results since FDAAA and 0.96 (0.64–1.44) across all readable trials, including those read from papers; clinician-rated scales (0.82), objective physiology (1.00), disease events (0.83) and oncology's response and progression endpoints all have intervals spanning 1. So these trials cannot tie the advantage genetically supported programs show in advancing to any one kind of endpoint.


### Kinds of evidence

**Cohort.** Phase entries in 2008–2019 with an industry trial sited in the US in that phase: 10,206 entries of 8,608 programs, 7,654 of them with a single resolved human protein target and a disease. Every line is frozen at the year before entry.

**Structure.** Evidence is grouped by the experimental system that produced it, in the broad categories of one list of kinds of evidence shared by the evidence chart and the label of where each target hypothesis came from (agreed 2026-11-20). Each kind is evidence about the target or about the drug, and is made of facts: questions answered by exactly one value for every entry they apply to, such as which inherited variants link the gene to the disease (rare only, common only, both, none). Whether evidence agrees with the drug's direction is not a fact of its own: it crosses a fact about the gene with what the drug does to its target. No kind is split by the database it comes from. A kind that exists only for some diseases is compared only within them: entries outside its scope have no value, not a "no".

* **Human genetics.**
  * **Human genetics:** germline evidence for the disease (rare-variant or Mendelian, GWAS, or both), and what losing the gene does to disease risk by the labelled mechanism.
  * **Tumour genetics** (oncology): the gene recurrently mutated in the cancer, by whether the mutations activate or inactivate it.
  * **Curated pathway:** a curated human disease mechanism (Reactome's human pathways) shows a mutation that causes the disease in people disrupting the target.
* **In vitro and ex vivo:** human cells and tissue studied outside the body, whether measured as taken from patients or changed by experiment.
  * **Diseased tissue:** the target's RNA level changed by at least 2.1-fold in diseased tissue against normal tissue, higher in at least one comparison or lower only; and, shown beside it (‡, described below), the target's protein differing in patients' diseased tissue in a published study.
  * **Changing the target in primary human cells or tissue changes a disease feature** (‡, described below).
  * **Changing the target in an established cell line changes a disease feature** (today oncology, entries from 2015, until the literature part is built): every source counts on the entries it reaches, and an entry no source reaches has no value. Today the only source is knockout screens: in screens published before entry, cancer cell lines of the program's tumour type need the gene (gene effect −0.5 or lower in at least two lines and 20% of the type's screened lines, genes on that year's common-essential list excluded). The screens are genome-wide RNAi screens (Achilles, Project DRIVE, Marcotte breast lines; DEMETER2 scores) and CRISPR screens (Avana; CERES scores), each line dated by the paper or release that first made it public (2014–2018), and Project Score's CRISPR priority targets, first published in 2019, which reach no entry in the window and are also shown on today's data, as hindsight. The scores are 2018–19 reprocessings of those screens: the screen data existed before entry, but these exact scores were computed later.
* **Animals.**
  * **Mouse genetics:** mice with the target gene knocked out or mutated whose phenotype resembles the disease, by how closely, and which way the models favour moving the gene's function.
  * **Animal model pharmacology:** a non-genetic change to the target (a drug, antibody or siRNA) alters an animal model of the disease. The agent does not split it: today its only source is published studies of the program's own drug in a model of the disease, and studies of other agents will pool into it once they are read from the literature (described below).
* **Human.**
  * **Observational biomarker:** the target or its product, measured in patients' blood, another fluid or by imaging, tracks the disease in an observational study (‡, described below). Published clinical observations are shown beside the FAERS side effects under clinical observation (‡).
  * **Approved on the target:** a drug on the target was already approved before entry, in one of three bands of how close its disease is to the program's: the same or a very close disease (Lin similarity ≥ 0.8; the pair is *validated at entry*), a related disease (Lin 0.5 to 0.8), or only unrelated diseases. The bands are one kind because they are one fact, but they point in opposite directions, so the chart and the stop analysis show them apart.
* **The drug** (about the drug; none of it says the target is right).
  * **Binding** (small molecules): best potency at the primary target from assays published before entry, 10 nM or better, 10 to 100 nM, or weaker (the plan first read 10 nM for its line, a typo corrected on 2026-11-04 before any outcome was tested), selectivity over the best off-target, among drugs measured on both, and whether the drug's effect was measured in living cells (a functional, cell-based assay at a primary target published before entry), which the compiled dataset gained on 2026-11-20 after Section 2 had already reported it. Biologics have no potency fact: ChEMBL holds no potency measurement at a human target for any antibody, bispecific antibody or antibody–drug conjugate with a Phase 2 or later program, and a probe of 40 antibody and protein programs found that the affinities published before entry are almost all 100 nM or better (16 of 17), so a fact at that threshold would mark only whether a value had been published. Safety-pharmacology assays such as hERG and cytochrome P450 inhibition are not included: few are published before entry, and those that are are not a fair sample.
  * **Pharmacokinetics or target engagement measured in healthy animals** (described below).
  * **The drug shown to act on its target in people** (described below).
  * **Molecule properties** (small molecules; stored and in the table below, not drawn on the chart): drug-like properties (at most one Rule-of-5 violation) and, for neurology and psychiatry programs, brain-penetrant properties (polar surface area under 90 Å², molecular weight under 450, at most three hydrogen-bond donors). Properties are PubChem's computed values, or ChEMBL's for molecules PubChem does not list; a structure does not change, so they hold at any entry.
* **Target safety risk**, kept apart: the target does not tolerate loss of function, its knockout mouse dies before weaning, or it is essential in most cell lines (no list before 2019, so shown with hindsight). Two exploratory safety facts, added on 2026-11-08, are tested against safety stops but make up no kind: a mutant-mouse phenotype in a vital organ, and an earlier drug on the target stopped for safety.

**The chart.** The evidence chart draws each kind with an estimate under a heading for its broad category, with marks coloured by whether the kind is about the target or the drug, and under some kinds the values of one of their facts, which do not overlap (for human genetics: rare variants only, common variants only, both). The cell-line row rests on cancer programs entering from 2015, when the cell-line screens began, and its range is wide: a target the tumour type's cell lines depend on in the dependency screens went with approval 0.46× (0.12–1.19; 235 of 1,837 entries) and with advancing from Phase 2 0.53×.

**Lines tried but not measured.** The chart draws only lines with an estimate. The table below also lists the ones we tried and could not measure: a line held by too few programs to estimate (such as both common and rare variants for the same disease, and the large-scale mouse knockout screen); and a line whose data first appeared in 2019, after every program in the window had started (CRISPR screens and the list of genes most cell types need, which the table also shows with hindsight). The lines read from the published literature are drawn but marked exploratory, because their searches missed part of the studies that exist (below).

**How a kind is formed.** An entry has a kind of evidence when any fact that makes it up takes one of the kind's evidence values, and lacks it when none does. Each fact counts on the entries it applies to, so a kind's absence rests on whichever facts reach that entry: cancer-cell dependency counts only for cancer programs from 2015, brain-penetrant properties only for brain diseases. Hindsight and exploratory facts do not count. An entry on which every fact of a kind is unknown (not measured, not searched, not scored) has no value. On 2026-11-20 these kinds and broad categories replaced the categories the plan registered on 2026-11-03: the registered categories did not say which evidence was about the target and which about the drug, and the chart and the origin label each used their own grouping. The lines that split a kind by source (literature-curated and screened mice, the dependency screens and Project Score) are read from the source data and estimated in the table below, not stored as facts. Every line the categories held is still estimated, in the table below, from the same facts; the kinds and their values are new groupings chosen after the category results were seen, so they are exploratory. The first build treated unknown as absent: for the molecule category, 582 of the small molecules counted as lacking it had no known structure and no measurement. That build was corrected on 2026-11-04, before the category results were published.

**Estimates.** For each line, among the entries it applies to: relative success to approval (skipped phases count as passed and carry the features of the entry that skipped them; intervals resample primary-target sets); the risk ratio of advancing within four years of Phase 2 entry, from the modified Poisson model of the Phase 2 analysis (adjusted for disease area, modality, entry period, novelty and target precedent, errors clustered by primary-target set; an entry with no resolved target is its own cluster); and, for evidence about the target or the drug, the risk ratio of an efficacy stop among Phase 2 and 3 entries, or for target safety risk of a safety stop among Phase 1–3 entries. A line with fewer than 100 exposed entries or 15 distinct target sets is described, not estimated. As a sensitivity, each Phase 2 model also holds fixed whether the trials that opened the phase enrolled patients by a molecular biomarker, which an LLM read from their eligibility criteria (19% of entries). Lines already reported before the amendment (human genetics, tumour genetics, diseased tissue, mouse genetics, safety risk, potency) were regrouped knowing their results, so their estimates by kind are not new confirmations.

**Hypotheses added.** N1 (selectivity), N2 (drug-likeness, and brain-penetrant properties in neurology and psychiatry, tested together by taking the larger p) and N3 (potency outside oncology, with human genetics and drug-likeness held fixed) are Holm-corrected as a family of three. N3 first tested the whole molecule category; on 2026-11-04, before any outcome was tested, it was narrowed to potency, because drug-likeness alone covered most small molecules and would have dominated the category.

**Target literature (‡).** Evidence about the target's biology that exists only in papers was read from the literature for every target and disease in the cohort: titles and abstracts from PubMed and Europe PMC, a semantic index of papers, and a web search by a model that reads full text and follows citations; a model then read each paper for seven kinds of evidence (primary cells, cell lines, protein in patients' tissue, a non-genetic change in an animal model, a knockout or transgene in an animal model, an observational biomarker, a clinical observation), and a paper counts when it is original data about this target in this disease, published by the year before entry. No literature search is complete. On 100 targets and diseases, every candidate paper any search found was read again by a stronger model with the full text, and against that confirmed set our search found 82% to 97% of the targets and diseases that had such a study, and more of them than an independent web search did; between 69% and 89% of the targets and diseases it marked had a confirmed study (fewer than a third for clinical observations, which the chart therefore shows by count alone, with no estimate). Those two rates correct the chart's estimates for the literature rows (‡): each row shows the relative success corrected for the programs the search misses and the ones it wrongly marks, with the uncertainty of both rates in its interval. The rows are descriptive: the kinds did not pass the pilot gate the plan set for them. Four kinds that reached 80% on both rates (primary cells, an agent other than the drug in an animal model, protein in patients' tissue, a knockout or transgene in an animal model) were registered for a test on programs entering Phase 2 in 2020–2022, before their outcomes were computed.

**Literature lines.** Whether the drug itself had been tested in an animal model of the disease, its pharmacology in healthy animals, and target engagement measured in people were to come from published abstracts, screened by an LLM. The plan admitted them only if, on a seeded pilot, retrieval found at least 80% of the qualifying studies that agents with web access listed blind, a second model agreed with the screen (κ ≥ 0.60), and at least 8% of Phase 2 entries carried the line. Screening was accurate, but retrieval was not: a search by drug and disease found 22%, 22% and 25% of the reference studies of the three kinds. One second version, fixed in advance and scored on a fresh reference set, searched by every name of the drug alone and found 48%, 29% and 59% of the reference studies indexed in PubMed. Neither version passed. At the user's direction the plan was amended to allow a third attempt, with no cap on abstracts per drug and with Firecrawl's research index, scored on a third blind reference set. It found 74% of the reference studies of the drug in an animal model of the disease (83% of those indexed in PubMed), 67% of those in healthy animals and 39% of those measuring target engagement in people, so none passes as registered. At the user's direction the three lines are reported as exploratory: the chart draws them, marked, and no conclusion of the report rests on them. Studies missed at random would pull each estimate toward no difference; they would not reverse it. Papers name animal models by their assay rather than the disease, and well-studied drugs have more abstracts than any search can keep; much of this evidence also sits in conference abstracts and company filings that no search of abstracts reaches.


### Limitations

* **Registry programs are not Biomedtracker programs.** BIO counts transitions that analysts record for programs companies disclose; this report counts programs from registered trials. Trials registered only outside ClinicalTrials.gov (ChiCTR, EU CTR, CTIS) are missing, so programs developed there look suspended. Restricting to programs with a US site removes most of the difference.
* **Suspension is inferred from inactivity.** A program counts as suspended when none of its trials has been active within 24 months. The rates move with that window (sensitivity table); BIO dates suspensions from company disclosures instead.
* **Section 1 stops at 2019 entries.** Programs that entered a phase in 2020–2025 are largely still running, and the success rate counts only resolved programs, so the headline takes entries from 2008–2019, each with at least six years to resolve. Entries from 2015–2025 are shown as a sensitivity.
* **Older entrants are recorded less completely.** Phase 1 trials need not be registered, and registration grew more complete over the window. CBER approvals (vaccines, blood products, cell and gene therapies) are read from letters only from 2015, and earlier ones are dated from current labels.
* **Outcome is FDA approval only.** Approvals elsewhere count as no approval.
* **Symptom and procedure indications without a MONDO term** (pain, cough, contraception; about 3% of trials) are grouped in each entity's disease-unspecified program, followed through Phase 2 but not to approval.
* **Most stopped programs give no reason.** Reasons come from the registry's why-stopped field, posted results and abstracts of results papers. Published results favour positive findings, and a missing reason is reported as such, not inferred. A vague reason ("sponsor decision", "business reasons") may hide an efficacy or safety result. Where the registry gives no usable reason, the cause was traced from company releases, filings and news (appendix on stops); the efficacy share after tracing is an upper estimate, and safety is likely under-counted.
* **The model declines some products.** Claude declines to classify some products derived from pathogens, toxins or live bacterial and viral vectors (botulinum and plague vaccines, oncolytic viruses, engineered bacteria) on every attempt: 0 entities have no resolved target and 0 no modality, so they fall out of the evidence analysis and the modality strata.
* **Constraint is current; essentiality starts in 2019.** gnomAD v4.1 constraint comes from that release, not as of phase entry. The common-essential flag uses the last DepMap release of each year from 2019, when DepMap first published the list; programs that entered a phase before 2020 are never flagged, so the flag is a lower bound for them.
* **Evidence as of phase entry undercounts.** Only dated evidence counts as of entry. Cancer Gene Census, Orphanet, UniProt, Reactome and PanelApp entries without a publication, and IMPC knockouts first released after 2024, have no date; a sensitivity scores human genetics on all evidence known by 2026, dated or not.
* **The Phase 2 analysis rests on labels made for it.** The trial endpoint class, the germline mechanism of each target in each disease and the orientation of each mouse model were classified by an LLM without the drug's name. The endpoint classifier was audited on 43 trials (43 classes and 43 governing outcomes right); the mechanism and mouse labels were spot-checked, and the errors found there led to a revised prompt rather than hand corrections.
* **Some evidence is dated approximately.** Open Targets dates ClinVar records by their latest review; here each record takes the year it was created, read off its accession number, so a variant first submitted as uncertain and reclassified pathogenic later counts from its first submission. IMPC knockouts take the year of the first IMPC data release with calls for the allele (none before 2015) and MGI models the year of their first paper. Open Targets dates every Project Score row 2024, from the re-analysis that now supplies it; here each target–cancer pair takes the year of the first Open Targets release that listed it (71 pairs from 2019, 174 from 2024). Gene-burden results start in 2019, and GWAS on measurement traits cannot be matched to a disease, so these lines are undercounted in the Phase 2 analysis.
* **The Phase 2 analysis's post-hoc checks are exploratory.** The direction analyses and the three direction rules were added after the plan was committed, once their labels existed; their intervals are not corrected for the number of comparisons.


## Sources

* Cook D et al. (2014). [Lessons learned from the fate of AstraZeneca's drug pipeline: a five-dimensional framework](https://doi.org/10.1038/nrd4309). *Nature Reviews Drug Discovery* 13, 419–431.
* Harrison RK (2016). [Phase II and phase III failures: 2013–2015](https://doi.org/10.1038/nrd.2016.184). *Nature Reviews Drug Discovery* 15, 817–818.
* Minikel EV et al. (2024). [Refining the impact of genetic evidence on clinical success](https://doi.org/10.1038/s41586-024-07316-0). *Nature* 629, 624–629.
* Morgan P et al. (2018). [Impact of a five-dimensional framework on R&D productivity at AstraZeneca](https://doi.org/10.1038/nrd.2017.244). *Nature Reviews Drug Discovery* 17, 167–181.
* Nelson MR et al. (2015). [The support of human genetic evidence for approved drug indications](https://doi.org/10.1038/ng.3314). *Nature Genetics* 47, 856–860.
* Ringel MS, Scannell JW, Baedeker M, Schulze U (2020). [Breaking Eroom's Law](https://doi.org/10.1038/d41573-020-00059-3). *Nature Reviews Drug Discovery* 19, 833–834.
* Scannell JW et al. (2012). [Diagnosing the decline in pharmaceutical R&D efficiency](https://doi.org/10.1038/nrd3681). *Nature Reviews Drug Discovery* 11, 191–200.
* Scannell JW, Bosley J (2016). [When quality beats quantity: decision theory, drug discovery, and the reproducibility crisis](https://doi.org/10.1371/journal.pone.0147215). *PLoS ONE* 11, e0147215.
* Thomas D et al. (2021). [Clinical Development Success Rates and Contributing Factors 2011–2020](https://go.bio.org/rs/490-EHZ-999/images/ClinicalDevelopmentSuccessRates2011_2020.pdf). BIO, Informa Pharma Intelligence and QLS Advisors.
* Case-study primary sources are linked in the table.
