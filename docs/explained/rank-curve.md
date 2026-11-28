---
title: The barcode-rank curve
parent: Explained
nav_order: 1
---

# The barcode-rank curve
{: .no_toc }

A droplet run reports hundreds of thousands of barcodes, and a few thousand of them are cells.
To find those few thousand, nearly every method starts from the same picture: each barcode's
total, sorted from largest to smallest. This page builds that picture from the experiment up. It
covers where the barcodes come from, why the curve has the shape it has, what each way of drawing
it shows and hides, and how a sample of nuclei bends it out of shape. Every family of methods
reads this curve or something made from it, so the pages after this one assume it.

1. TOC
{:toc}

## From cells to barcodes

The curve is a record of an experiment, and its shape comes from the way the experiment works.
These are the steps of a 10x Chromium run, the platform behind both samples on these pages.
Drop-seq and inDrops use other beads but the same logic.

<div class="scd-panels">
<figure>
<img src="{{ '/assets/explained/schematic/dissociate.svg' | relative_url }}" alt="A piece of tissue becomes a suspension of single cells; one cell has burst and its RNA floats in the liquid">
<figcaption><span class="scd-step">1</span> <b>Dissociate.</b> The tissue is broken up into single cells; for nuclei, the cells are burst on purpose and their nuclei kept. Cells that break on the way spill their RNA into the liquid: the soup.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/partition.svg' | relative_url }}" alt="A row of droplets in oil, each with a bead and a little soup, one of them with a cell">
<figcaption><span class="scd-step">2</span> <b>Partition.</b> Cells, liquid and gel beads meet oil in a chip and break into droplets of about a nanolitre, most of them with one bead. So few cells are loaded that most droplets get none, but every droplet gets its share of the soup.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/tag.svg' | relative_url }}" alt="Two droplets: in one, a bead's primers hold the burst cell's RNA and a soup molecule; in the other, only soup">
<figcaption><span class="scd-step">3</span> <b>Lyse and tag.</b> In each droplet the bead releases its primers and any cell bursts. Every primer of a bead carries the bead's barcode and a UMI of its own, and copies whatever polyadenylated molecule it catches, the cell's or the soup's.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/amplify.svg' | relative_url }}" alt="Broken droplets pour their molecules into one tube; one copy joins the empty droplet's barcode to a cell's RNA">
<figcaption><span class="scd-step">4</span> <b>Pool and amplify.</b> The droplets are broken, and their molecules pooled and copied many times. Now and then a copy joins one molecule's barcode to another's RNA: a chimera, which puts a molecule on a barcode that never held it.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/sequence.svg' | relative_url }}" alt="Reads are grouped by barcode: one barcode gathers many molecules, another a few, a stray barcode one">
<figcaption><span class="scd-step">5</span> <b>Sequence and count.</b> Each read gives a barcode, a UMI and a gene, and reads from other libraries on the same flow cell can hop in. Molecules are counted by UMI, barcode by barcode: each barcode's total is a row of the raw matrix.</figcaption>
</figure>
</div>
<p class="scd-key">Colours, here and in the figures below:<span class="scd-swatch" style="background:#0072B2"></span>a cell's RNA<span class="scd-swatch" style="background:#E69F00"></span>the soup<span class="scd-swatch" style="background:#8c8c8c"></span>stray barcodes. Each bead's barcode has a colour of its own.</p>

### What a droplet is

A droplet is a reaction vessel with a label on it. It holds about a nanolitre of the suspension,
sealed in oil, and most droplets hold exactly one bead: Zheng et al. (2017) report about four in
five. Every molecule in the droplet that the bead's primers catch is copied with the bead's
barcode, and nothing outside the droplet is. So a barcode stands for a droplet, and its total
counts the molecules that droplet held, whatever they were.

### Why most droplets hold no cell

Cells reach the chip at random, so the number of cells in a droplet is close to Poisson. With
$$\lambda$$ cells per droplet on average,

$$P(k \text{ cells}) = \frac{e^{-\lambda} \lambda^k}{k!}$$

Two cells in one droplet share a barcode. Such a doublet looks like a single cell that never
existed, so a run is planned to keep doublets rare. Among the droplets that hold a cell, the share
with more than one is

$$\frac{1 - e^{-\lambda} - \lambda e^{-\lambda}}{1 - e^{-\lambda}} \approx \frac{\lambda}{2}$$

so the doublet rate is set by $$\lambda$$, and $$\lambda$$ by how many cells are loaded. Keeping
doublets to 1 % of the cells needs $$\lambda \approx 0.020$$, and then 98 % of droplets hold no
cell. 10x's user guide for 3′ v3.1 lists 0.8 % multiplets for 1,000 cells recovered, rising to
7.6 % for 10,000. Even at that heaviest load the same arithmetic gives $$\lambda \approx 0.16$$,
and 86 % of droplets stay empty. Empty droplets are not a fault of the method: they are the price
of rare doublets.

The curve counts its own droplets. PBMC 1k has 105,520 barcodes with at least 3 UMIs: its 1,222
cells and, near enough, one barcode for every droplet that caught a bead but no cell. That is one
cell for every 86 droplets, $$\lambda \approx 0.012$$.

### Why an empty droplet is not empty

The liquid around the cells is not clean. Cells that die or break during dissociation release
their RNA, and it floats free: the soup, also called ambient RNA. A droplet encloses its share of
that liquid whether or not it catches a cell, and the bead's primers copy those molecules exactly
as they copy a cell's. An empty droplet holds about

$$\text{soup concentration} \times \text{droplet volume} \times \text{share captured}$$

molecules. Every droplet has the same expectation, so empty droplets cluster: half of PBMC 1k's
hold 7 UMIs or fewer, and 99 % hold 23 or fewer. The soup's make-up is that of the cells that
broke, each weighted by how much RNA it released, so it leans toward the fragile types.

A cell's droplet holds the same soup on top of the cell's own RNA. Janssen et al. (2023) measured
this background at 3 to 35 % of a cell's UMIs on average, depending on the sample, and traced most
of it to the soup. Chimeras (step 4) are a second, smaller way in: a few per cent of molecules can
change barcode (Dixit 2016; Fleming et al. 2023), so an empty droplet holds some cell RNA, and a
cell some of its neighbours'.

### Barcodes no droplet owned

The raw matrix lists every barcode on 10x's list, carried by a droplet or not: 6,794,880 rows for
PBMC 1k, of which 234,600 hold at least one UMI. Of those, 115,238 hold exactly one UMI and 13,842
hold two. That is more barcodes than there were droplets, so most of them cannot be droplets.
They are barcodes that a molecule reached by accident. The CellBender authors suggest errors that
turn one valid barcode into another, and impure barcode oligos on the beads; where libraries share
a flow cell, reads also hop from one library into another (Griffiths et al. 2018; Farouni et al.
2020). Each accident is rare and brings a molecule or two, but a run has millions of molecules to
go astray. These pages call them **stray barcodes**. They hold only 1.4 % of PBMC 1k's UMIs but
are more than half of its barcodes, and the spinal cord nuclei have 963,787 of them.

## Three kinds of barcode

<div class="scd-panels">
<figure>
<img src="{{ '/assets/explained/schematic/cell.svg' | relative_url }}" alt="A droplet with a bead, a cell and a little soup, beside a rank curve whose plateau is marked">
<figcaption><b>A cell.</b> Thousands of UMIs: the cell's own RNA, plus its droplet's share of the soup. Cells make the plateau.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/empty.svg' | relative_url }}" alt="A droplet with a bead and a little soup but no cell, beside a rank curve whose shoulder is marked">
<figcaption><b>An empty droplet.</b> A few UMIs to a few dozen for whole cells, a few hundred for nuclei: soup and nothing else. Empty droplets make the shoulder.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/stray.svg' | relative_url }}" alt="A single molecule on a barcode with no droplet, beside a rank curve whose flat tail is marked">
<figcaption><b>A stray barcode.</b> One or two UMIs, on a barcode that no droplet of the run owned. Stray barcodes make the flat tail.</figcaption>
</figure>
</div>

Sort the barcodes by total and plot each total against its place in the order, and you have the
barcode-rank curve. Some notation, used from here on:

- barcode $$b$$ has total $$t_b$$, its number of UMIs;
- the $$n$$ barcodes with at least one UMI, sorted, have totals $$c_0 \ge c_1 \ge \dots \ge c_{n-1}$$;
- the barcode at index $$i$$ has rank $$r = i + 1$$.

On log-log axes, which give each factor of ten the same room ([Four ways to draw
it](#four-ways-to-draw-it) compares the drawings), PBMC 1k looks like this:

![The rank curve of PBMC 1k on log-log axes, with the plateau, the cliff, the shoulder and the tail labelled]({{ '/assets/explained/rank-anatomy.png' | relative_url }})

The blue points are the 1,222 barcodes 10x called cells. Each kind of barcode owns a stretch:

- **Cells: the plateau.** A cell's droplet holds thousands of molecules, here a median of 6,628
  UMIs. Cells differ in type, in size and in how well their RNA was captured, by factors rather
  than by increments, so their totals spread over two orders of magnitude, from 503 to 56,884. On
  log axes that spread is the gently falling plateau.
- **Empty droplets: the shoulder.** 104,298 barcodes with at least 3 UMIs that 10x did not call,
  most of them holding a few UMIs to a few dozen.
- **Stray barcodes: the tail.** 129,080 barcodes with one or two UMIs. They tie, so the tail is
  flat.

Between the plateau and the shoulder the curve falls off a cliff, and where the cliff starts, the
curve bends: the knee.

A simulation makes the parts explicit. The package's simulator (`scd.simulate_droplets`) draws
log-normal totals for 1,500 cells, 8,000 empty droplets and 30,000 stray barcodes:

![A simulated rank curve coloured by kind of barcode, and the histogram of the same totals]({{ '/assets/explained/rank-toy.png' | relative_url }})

Each kind of barcode owns a stretch of the curve, and each is a hump in the histogram on the
right. Move the sliders to change the populations. The cliff only exists when cells hold far more
than empty droplets: bring the two medians within a factor of ten of each other, and the cliff
becomes a bend.

<div class="scd-widget" data-widget="toy"></div>

## A survival function on its side

The curve has a simpler description when you turn it on its side. Read it as "how many barcodes
have at least this many UMIs":

$$r(c) = \#\{\, b : t_b \ge c \,\}$$

This is the empirical survival function of the totals, scaled by the number of barcodes. The
rank curve is the same function with its axes swapped. With three populations it is a sum of
three survival functions:

$$r(c) = N_{\text{cell}}\, S_{\text{cell}}(c) + N_{\text{empty}}\, S_{\text{empty}}(c) + N_{\text{err}}\, S_{\text{err}}(c)$$

Several features of the curve follow from this sum:

- **Above the ambient range** only cells contribute, so $$r(c) = N_{\text{cell}} S_{\text{cell}}(c)$$.
  This is the plateau, read sideways.
- **Between the two populations** few barcodes have counts. There, $$r(c)$$ barely changes: it
  holds near $$N_{\text{cell}}$$ while $$c$$ falls by a factor of a hundred. Drawn the usual way
  round, that flat stretch of $$r(c)$$ is the vertical cliff, and it stands at the rank equal to
  the number of cells. The cliff is vertical when no barcode lies between the populations. It
  leans when barcodes fill the gap: low-quality cells, cell fragments, or droplets rich in ambient
  RNA.
- **Within a population**, $$r(c)$$ falls fastest where that population's counts are densest.

![The PBMC 1k rank curve turned on its side above the histogram of its log totals]({{ '/assets/explained/rank-survival.png' | relative_url }})

The last point is the bridge to the histogram. Write $$u = \log_{10} c$$. The barcodes whose log
total lies between $$u$$ and $$u + du$$ number $$r(10^u) - r(10^{u + du})$$. So the histogram of
log totals is $$-\,dr/du$$, the slope of the sideways curve. Each steep fall in the top panel
is a hump in the bottom one.

The rank curve and the histogram hold the same information: one is the integral, the other the
derivative. The families differ in which one they read:

- **Knee geometry** reads the integral. It is smooth, so rules on it need little smoothing.
- **Density rules** read the derivative. A derivative of data is noisy, so they choose a
  bandwidth.

## Four ways to draw it

The same totals can be drawn in several ways, and each way shows something different.

![PBMC 1k drawn four ways: linear, log-log, cumulative share against log rank, and the histogram of log totals]({{ '/assets/explained/rank-views.png' | relative_url }})

- **Linear axes** show only the largest barcodes. The top 2,000 ranks fill the panel. Below a few
  thousand UMIs everything sits on the axis, and the 233,000 other barcodes are a line at zero.
- **Log-log axes** give each order of magnitude the same room, so cells, empty droplets and the
  tail all show. A stretch where counts fall as a power of rank, $$c \propto r^{-a}$$, is straight,
  with slope $$-a$$. The plateau has $$a$$ well below 1; the cliff has $$a$$ above 10.
- **The cumulative share** $$v_i / v_{n-1}$$ is the fraction of all UMIs held by the top
  $$i + 1$$ barcodes. It rises steeply through the cells (10x's 1,222 hold 90.7 % of PBMC 1k's
  UMIs) and then flattens. Its slope is the count itself: $$v_i - v_{i-1} = c_i$$. So the curve
  is concave, and where it stops rising is where the counts become small.
- **The histogram of log totals** shows the populations as humps, with a valley between cells and
  empty droplets.

Every method in the knee family picks one of these drawings. On the
[next page](knee/index.md), the same rule applied to different drawings lands on different
barcodes.

## Whole cells against nuclei

![The rank curves of PBMC 1k and of mouse spinal cord nuclei side by side]({{ '/assets/explained/rank-nuclei.png' | relative_url }})

The two samples differ in how much a cell holds relative to the ambient RNA:

| | PBMC 1k | spinal cord nuclei |
|---|---|---|
| UMIs per called cell (median) | 6,628 | 2,237 |
| UMIs per empty droplet (median at ranks 2–10 × the cells) | 13 | 215 |
| ratio | about 500 | about 10 |

A nucleus holds a fraction of a cell's RNA, and dissociating tissue to nuclei releases far more
ambient RNA. With a ratio of 10 the two humps of the histogram touch, and the cliff softens into
a gradual bend. 10x's 15,257 cells run well into it.

The nuclei's empty droplets hold so much ambient RNA that they form a plateau of their own, about
200 UMIs high, which ends in a second cliff near rank 155,000. Below it are the stray barcodes. A
rule that looks only at the shape of the curve now sees two bends, a gradual one and a sharp one,
and nothing in the shape says which of them is the cells. Most of the differences between knee
rules on the next pages appear on this sample.

## Where each family looks

| Family | What it reads |
|---|---|
| Rank and threshold | one point of the curve: a rank, or a count scaled from the top |
| [Knee geometry](knee/index.md) | the shape of the curve: where it bends |
| Density | its derivative: a valley in the histogram of log totals |
| Mixture | the derivative again, modelled as a sum of components |
| Test against ambient | not the curve but each droplet's content; the curve only chooses which droplets are surely empty |
| Classifier | features beyond the total: genes detected, the mitochondrial or unspliced fraction |

## Further reading

- Macosko et al. 2015, Highly parallel genome-wide expression profiling of individual cells using
  nanoliter droplets, *Cell* 161:1202–1214,
  [doi:10.1016/j.cell.2015.05.002](https://doi.org/10.1016/j.cell.2015.05.002). Drop-seq, and
  the cumulative curve whose bend sets the number of cells.
- Lun et al. 2019, EmptyDrops: distinguishing cells from empty droplets in droplet-based
  single-cell RNA sequencing data, *Genome Biol* 20:63,
  [doi:10.1186/s13059-019-1662-y](https://doi.org/10.1186/s13059-019-1662-y). The barcode-rank
  plot, and why the ambient RNA is information.
- Young & Behjati 2020, SoupX removes ambient RNA contamination from droplet-based single-cell RNA
  sequencing data, *GigaScience* 9:giaa151,
  [doi:10.1093/gigascience/giaa151](https://doi.org/10.1093/gigascience/giaa151). Where the
  ambient RNA comes from, and how much of each cell it makes up.
- [Visualising calls](../guides/visualising.md): the package's own knee and density plots.

<script src="{{ '/assets/explained/widgets.js' | relative_url }}" defer></script>
