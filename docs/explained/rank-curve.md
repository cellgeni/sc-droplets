---
title: From droplets to the rank curve
parent: Explained
nav_order: 1
---

# From droplets to the rank curve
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

Cells reach the chip at random, so how many a droplet catches is a matter of chance. Three numbers
decide it:

- $$D$$, the number of droplets: about 100,000 per channel (Zheng et al. 2017). PBMC 1k's curve
  agrees: it has 105,520 barcodes with at least 3 UMIs, about one for each droplet that caught a
  bead.
- $$N$$, the number of cells loaded.
- The load $$\lambda = N / D$$: the number of cells per droplet, on average.

Each cell lands independently of the others, so the number in any one droplet follows a Poisson
distribution with mean $$\lambda$$. That fixes the share of droplets of each kind:

| droplets with | share of all droplets |
|---|---|
| no cell | $$e^{-\lambda}$$ |
| one cell | $$\lambda e^{-\lambda}$$ |
| two or more cells | $$1 - e^{-\lambda} - \lambda e^{-\lambda}$$ |

Multiply each share by $$D$$ to get counts. Two cells in one droplet share a barcode: a doublet,
which looks like a single cell that never existed. Of the droplets that hold any cell, the share
holding two or more is

$$\frac{1 - e^{-\lambda} - \lambda e^{-\lambda}}{1 - e^{-\lambda}} \approx \frac{\lambda}{2}$$

so the load sets the doublet rate. 10x's user guide for 3′ v3.1 plans a run this way: load 1,600
cells to recover about 1,000, or 16,000 to recover about 10,000. With 100,000 droplets:

| | 1,600 cells loaded | 16,000 cells loaded |
|---|---|---|
| load $$\lambda$$ | 0.016 | 0.16 |
| empty droplets | 98,413 | 85,214 |
| droplets with one cell | 1,575 | 13,634 |
| droplets with two or more | 13 | 1,151 |
| doublets among the droplets with a cell | 0.8 % | 7.8 % |

The guide lists 0.8 % and 7.6 % multiplets for these loads: the same arithmetic, with about
100,000 droplets (its rates fit 99,733 and 102,526). Only about 60 % of the cells loaded are
recovered as cells, so PBMC 1k's 1,222 called cells among its 105,520 droplets put a floor of
0.012 under its load.

![Grids of 200 droplets at loads of 0.016, 0.16 and 1, with empty droplets white, single cells blue and multiplets vermillion, above the share of each kind of droplet against the load]({{ '/assets/explained/rank-loading.png' | relative_url }})

The grids draw 200 droplets at each load; the curves below show every load at once. Fewer empty
droplets cost more doublets. Keeping doublets to 1 % of the cells needs $$\lambda \approx 0.020$$,
and then 98 % of droplets hold no cell. The heavier load in the table still leaves 85 % empty, and
loading as many cells as droplets ($$\lambda = 1$$) would make 42 % of the occupied droplets
doublets. Empty droplets are not a fault of the method: they are the price of rare doublets.

### Why an empty droplet is not empty

<div class="scd-panels">
<figure>
<img src="{{ '/assets/explained/schematic/soup-liquid.svg' | relative_url }}" alt="A suspension with cells and soup spread evenly through it, and two droplet-sized scoops of it, one with a cell">
<figcaption><b>The liquid.</b> The soup spreads through the whole suspension, so every droplet-sized scoop of it holds about the same amount, with a cell or without one.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/soup-droplets.svg' | relative_url }}" alt="The two scoops as droplets: a bead with soup, and a bead with a cell and the same soup">
<figcaption><b>Two droplets.</b> Each keeps its scoop. The empty droplet holds the soup and nothing else; the cell's droplet holds the cell and the same soup.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/soup-counts.svg' | relative_url }}" alt="Two bars: the empty droplet's barcode counts a short run of soup, the cell's barcode the same run plus a long run of its own RNA">
<figcaption><b>Two counts.</b> The soup gives each barcode tens of molecules. The cell adds thousands of its own on top.</figcaption>
</figure>
</div>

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
They are barcodes that a molecule reached by accident, and three accidents are suspected:

<div class="scd-panels">
<figure>
<img src="{{ '/assets/explained/schematic/stray-misread.svg' | relative_url }}" alt="A barcode of six blocks with one block changed, which makes it a different valid barcode that now holds the molecule">
<figcaption><b>A misread barcode.</b> An error in sequencing or in making the bead changes one base, and the barcode becomes another valid one that no droplet carried. That barcode now holds the molecule.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/stray-primer.svg' | relative_url }}" alt="A bead whose primers carry its barcode, all but one, which carries another barcode and has caught a molecule">
<figcaption><b>A stray primer.</b> Making beads is not perfect: a few of a bead's primers carry another barcode. One that happens to be valid tags its molecule under a barcode of its own.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/stray-hop.svg' | relative_url }}" alt="Two libraries' reads on one flow cell; one read hops from the right-hand library into the left-hand one, bringing a barcode the left-hand library never had">
<figcaption><b>A hop between libraries.</b> Libraries sequenced on one flow cell swap a small share of their reads. A read that hops in brings a barcode that this library never had.</figcaption>
</figure>
</div>

The CellBender authors suggest the first two; Griffiths et al. (2018) and Farouni et al. (2020)
measured the third. Each accident is rare and brings a molecule or two, but a run has millions of
molecules to go astray. These pages call them **stray barcodes**. They hold only 1.4 % of PBMC 1k's UMIs but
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

Here is the curve twice, on log-log axes, which give each factor of ten the same room ([Four ways
to draw it](#four-ways-to-draw-it) compares the drawings). On the left is a simulation, where every
barcode's kind is known: the package's simulator (`scd.simulate_droplets`) draws 1,500 cells around
3,000 UMIs, 8,000 empty droplets around 15 and 30,000 stray barcodes around 2. On the right is
PBMC 1k, where only 10x's calls are known:

![The rank curve on log-log axes, simulated and coloured by kind beside PBMC 1k, each with the plateau, the cliff, the shoulder and the tail labelled]({{ '/assets/explained/rank-anatomy.png' | relative_url }})

In PBMC 1k the blue points are the 1,222 barcodes 10x called cells. Each kind of barcode owns a
stretch:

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

## Why the curve falls off a cliff

Read the curve where the cells end. PBMC 1k has 1,174 barcodes with at least 1,000 UMIs and 1,844
with at least 30. From 1,000 UMIs down to 30, a factor of 33, the curve moves 670 ranks; the next
factor of three, down to 10 UMIs, takes 20,580 more. Why is the fall so abrupt?

### Turn the curve on its side

A rank is a count of barcodes. The barcode at rank $$r$$ has the $$r$$-th largest total, so $$r$$
barcodes hold at least as much as it does. Ask the same question the other way round, for any
count $$c$$:

$$r(c) = \#\{\, b : t_b \ge c \,\}$$

the number of barcodes with at least $$c$$ UMIs. It is also the rank of the last barcode with at
least $$c$$, so it is the rank curve with its axes swapped: the same curve, turned on its side. In
this form the three kinds of barcode simply add up. The barcodes with at least $$c$$ UMIs are the
cells with at least $$c$$, plus the empty droplets with at least $$c$$, plus the stray barcodes
with at least $$c$$:

$$r(c) = N_{\text{cell}}\, S_{\text{cell}}(c) + N_{\text{empty}}\, S_{\text{empty}}(c) + N_{\text{stray}}\, S_{\text{stray}}(c)$$

Here $$N_k$$ is the number of barcodes of kind $$k$$, and $$S_k(c)$$ is the share of them with at
least $$c$$ UMIs: the kind's survival function, as statistics calls the chance of lasting past a
value. (It is written with "at least" rather than the usual "more than", so that $$r(c)$$ counts
a barcode with exactly $$c$$.)

The simulation from [Three kinds of barcode](#three-kinds-of-barcode) shows each term:

![On the left, each kind's count of barcodes at or above c and their sum, drawn against c; on the right, the same simulation as a rank curve, with the gap between the kinds shaded in both]({{ '/assets/explained/rank-components.png' | relative_url }})

Read the sum on the left from large counts down:

- **Above the soup**, only cells reach $$c$$, so $$r(c) = N_{\text{cell}} S_{\text{cell}}(c)$$: the
  plateau, read sideways.
- **In the gap** between the largest empty droplet (108 UMIs) and the smallest cell (388), every
  cell holds more than $$c$$ and no empty droplet holds as much: $$S_{\text{cell}} = 1$$ and
  $$S_{\text{empty}} = 0$$. The sum stands still at $$N_{\text{cell}} = 1{,}500$$ while $$c$$ falls
  by 0.56 decades. Turned back, as on the right, a flat stretch of $$r(c)$$ is a vertical stretch
  of the rank curve: the cliff, standing at the rank equal to the number of cells.
- **In the soup**, the empty droplets join, and $$r(c)$$ climbs by thousands within a factor of
  ten: the shoulder.

So the cliff is the gap between two populations, seen from the side. A droplet holds a cell or it
does not, and nothing in the experiment makes half a cell, so the gap is nearly empty. The cliff's
two dimensions each have a cause:

- **Its height** is the width of the gap in counts, $$\log_{10}$$(smallest cell / largest empty
  droplet) decades. That is less than the ratio of the medians, 200 in the simulation, because
  both populations spread toward each other. The more empty droplets there are, the further the
  largest of them reaches.
- **Its width** is the number of barcodes that fall into the gap: damaged cells, fragments of
  cells, droplets that caught more soup than most. With $$k$$ of them the cliff runs from rank
  $$N_{\text{cell}}$$ to $$N_{\text{cell}} + k$$, which on log axes is
  $$\log_{10}(1 + k / N_{\text{cell}})$$ decades. In PBMC 1k the cliff runs from rank 1,174 to
  1,844, only 0.2 decades, so it looks almost vertical.

PBMC 1k on its side behaves the same way. Split into 10x's cells and everything else, the sum stays
between 1,174 and 1,844 barcodes all the way from 1,000 UMIs down to 30, close to the 1,222 cells:

![PBMC 1k on its side: 10x's cells, everything else and their sum, above the histogram of the same totals]({{ '/assets/explained/rank-survival.png' | relative_url }})

### The slope is the histogram

The sideways curve also explains the histogram below it. Write $$u = \log_{10} c$$. The barcodes
whose log total lies between $$u$$ and $$u + du$$ are the ones the sideways curve loses across that
step, $$r(10^u) - r(10^{u + du})$$. So the histogram of log totals is the slope of the sideways
curve, turned over:

$$-\frac{dr}{du} = \sum_k N_k\, f_k(u)$$

where $$f_k$$ is kind $$k$$'s density of log totals. Each steep fall in the top panel is a hump in
the bottom one, and the flat stretch of the cliff is the valley between humps. The families of
methods divide along these lines:

- **Knee geometry** reads $$r$$ itself. Rules that measure distance from a chord need no
  smoothing; rules that measure curvature do.
- **Density** rules read $$-dr/du$$ and look for its valley. A derivative of data is noisy, so
  they choose a bandwidth.
- **Mixture** rules fit the right-hand side: one component $$N_k f_k$$ per kind.

## Where the cells sit, and when one looks empty

### What sets a cell's total

A cell's droplet holds the cell's RNA, times the share captured, plus the soup. Cell types differ
in how much RNA they hold, by factors, so each type sits at its own height on the plateau. The
figure labels 10x's cells by type and shows where each type sits; the strip under each curve gives
the make-up of each stretch of ranks.

![The rank curves of PBMC 1k and of the spinal cord nuclei, each above a strip showing which cell types fill each stretch of ranks, and beside histograms of each type's log totals against the soup's]({{ '/assets/explained/rank-types.png' | relative_url }})

- **PBMC 1k.** Myeloid cells, monocytes (median 9,558 UMIs) and dendritic cells (13,713), fill the
  top of the plateau: 219 of the top 300 barcodes. T, B and NK cells, with medians from 5,069 to
  6,717, fill the rest. Platelets, fragments of cells with little RNA, sit at the bottom, with a
  median of 1,330 UMIs at a median rank of 1,159 of 1,222. Below them, at ranks 1,135 to 1,239,
  are 41 barcodes with none of the markers, whose UMIs are almost all mitochondrial (median 98 %):
  the mark of a damaged cell that has lost its cytoplasm's RNA but kept its mitochondria.
- **Spinal cord nuclei.** Neurons (median 6,615 UMIs) fill the top: 2,733 of the top 3,000. Glia,
  that is oligodendrocytes, astrocytes and microglia, with medians from 1,627 to 1,743, fill the
  rest. The curve's gradual bend is where the neurons give way to the glia.

The labels are rough. Each of 10x's cells takes the type whose marker genes make up the largest
share of its UMIs, relative to that share in the average cell. The markers are LYZ, S100A8,
S100A9, CD14 and FCN1 (monocytes), FCER1A and CLEC10A (dendritic cells), CD3D, CD3E, IL7R and TRAC
(T cells), MS4A1, CD79A and CD79B (B cells), NKG7, GNLY and KLRD1 (NK cells) and PPBP and PF4
(platelets). For the nuclei they are Snap25, Rbfox3, Syt1 and Meg3 (neurons), Mbp, Plp1, Mobp and
St18 (oligodendrocytes), Pdgfra and Cspg4 (their precursors), Gja1, Aqp4 and Slc1a2 (astrocytes),
Cx3cr1, P2ry12 and Csf1r (microglia) and Cldn5 and Flt1 (endothelial cells). That is enough to see
where each type sits, not to annotate the samples.

On its side, the curve is now a sum with a term for each type as well as for each kind:

$$r(c) = \sum_{\text{types } t} N_t\, S_t(c) + N_{\text{empty}}\, S_{\text{empty}}(c) + N_{\text{stray}}\, S_{\text{stray}}(c)$$

Every type adds a fall of its own, so the plateau gets steps, and a step between two types can
look like a knee.

### Could an empty droplet pass for a small cell?

By its total, yes, once a type holds about as much as a droplet of soup. In PBMC 1k nothing comes
close: the smallest cell 10x called holds 503 UMIs, and 99 % of the droplets of soup hold 23 or
fewer. In the nuclei it nearly happens. A tenth of the glia hold fewer than about 650 to 800 UMIs,
while 99 % of the soup holds 491 or fewer, and the two humps touch in the histogram.

The reverse matters more in practice: a rule that reads only the total treats the cells nearest
the soup as soup. A cut on the count is also a cut on cell type, and what the knee rules keep
shows it. Of the 321 barcodes Kneedle keeps on PBMC 1k, 228 are myeloid. On the nuclei, 3,129 of
the 3,554 barcodes UMI-tools keeps are neurons, and so are 3,609 of dropbead's 4,506.

Cell types make the problem harder in three ways:

- **The plateau has steps.** Each type adds its own fall to the sum, so a rule looking for a bend
  can find one between types.
- **The smallest type sits next to the soup.** Whatever holds the least RNA is the first a
  threshold on the total loses: platelets in blood, glia in nervous tissue. Neutrophils are the
  textbook case, with little RNA and much RNase. In 10x's own
  [tutorial](https://www.10xgenomics.com/support/software/cell-ranger/latest/tutorials/cr-tutorial-neutrophils),
  Cell Ranger's default call finds 1,886 cells in a sample expected to hold about 8,000, and the
  neutrophils form a second knee below the first.
- **The soup looks like the cells that broke.** In brain nuclei it is mostly neuronal (Caglayan et
  al. 2022), so a glial nucleus close to the soup in total can also carry a neuronal signal.

What tells a small cell from a droplet of soup is its content, not its total: a cell's profile
differs from the soup's even when their totals match. That is the idea of the
[test against ambient](../overview/index.md#families):
[EmptyDrops](../methods/dropletutils/emptydrops.md), and the step
[Cell Ranger](../methods/cellranger/cellranger.md) added in 3.0 to catch cells with little RNA,
whose totals look like an empty droplet's. Features beyond the total, such as the mitochondrial
share of those 41 damaged cells or the unspliced share of a nucleus
([DropletQC](../methods/dropletqc/empty-drops.md)), belong to the classifier family.

## Whole cells against nuclei

![The rank curves of PBMC 1k and of mouse spinal cord nuclei side by side]({{ '/assets/explained/rank-nuclei.png' | relative_url }})

The two samples differ in how much a cell holds relative to the soup:

| | PBMC 1k | spinal cord nuclei |
|---|---|---|
| UMIs per called cell (median) | 6,628 | 2,237 |
| UMIs per empty droplet (median at ranks 2–10 × the cells) | 13 | 215 |
| ratio | about 500 | about 10 |

A nucleus holds a fraction of a cell's RNA, and a nuclei preparation bursts every cell on purpose,
which releases far more RNA into the liquid. The samples also differ in chemistry, 3′ v3 against
v4, and in counting: Cell Ranger 10.0 counted the nuclei's intronic reads, and Cell Ranger 3.0 did
not count the PBMC's. With a ratio of 10 the two humps of the histogram touch, and the cliff
softens into a gradual bend. 10x's 15,257 cells run well into it, and as the cell types showed,
the bend is where the neurons give way to the glia.

The nuclei's empty droplets hold so much soup that they form a plateau of their own, about 200
UMIs high, and the same sum explains how it ends. Below the soup and above the stray barcodes lies
a second gap: 158,149 barcodes hold at least 100 UMIs, and 160,601 hold at least 10. Across that
factor of ten, $$r(c)$$ holds at $$N_{\text{cell}} + N_{\text{empty}}$$, and turned back that is a
second cliff, between those two ranks. It counts the droplets too: 15,257 nuclei among about
160,000 droplets is $$\lambda \approx 0.10$$, which by the Poisson arithmetic above makes about 5 %
of the nuclei doublets.

A rule that looks only at the shape of the curve now sees two bends, a gradual one and a sharp
one, and nothing in the shape says which of them is the cells. Most of the differences between
knee rules on the next pages appear on this sample.

## Four ways to draw it

The same totals can be drawn in several ways, and each shows something different. Each figure below
draws the simulation, coloured by kind, beside PBMC 1k. Each subsection says what is plotted, what
the drawing shows and hides, and which methods read it.

### Linear axes

Plot each total $$c_i$$ against its rank $$r = i + 1$$ on ordinary axes. This is the curve as it
comes, and it shows very little:

![Linear axes: the simulation and PBMC 1k, each with an inset of its top 2,000 ranks]({{ '/assets/explained/rank-view-linear.png' | relative_url }})

The largest barcodes take all the height. On an axis that reaches PBMC 1k's 56,884 UMIs, an empty
droplet's 13 is a hair above zero, and the barcodes after the cells lie along the axis. The cells
take the first 1,222 of 234,600 ranks, a sliver at the left. To see anything you must crop, and
then the picture depends on where you crop. The inset's top 2,000 ranks show the cells' own shape:
a bend near rank 300, where, as the cell types showed, myeloid cells give way to lymphocytes.

Who reads it: [Kneedle](knee/kneedle.md), which scales the counts and ranks of the barcodes with at
least 1,000 UMIs to a unit square. It finds that bend (321 cells), far above the cliff.

### Log-log axes

Plot $$\log c_i$$ against $$\log r$$. Each factor of ten gets the same room on both axes, so a
barcode with 1 UMI shows as clearly as one with 50,000, and rank 1 as clearly as rank 234,600:

![Log-log axes: the simulation coloured by kind, and PBMC 1k with the fitted slope of its plateau, cliff and shoulder]({{ '/assets/explained/rank-view-loglog.png' | relative_url }})

A straight stretch is a power law. If $$c \propto r^{-a}$$, then
$$\log c = \text{constant} - a \log r$$, a line of slope $$-a$$. Read the slope as an elasticity:
the percentage fall in count for a one per cent rise in rank. On PBMC 1k:

- the plateau has $$a = 0.41$$ over ranks 10 to 1,000, so doubling the rank costs a quarter of
  the count;
- the cliff has $$a = 17$$ between 300 and 100 UMIs, where a 7 % step in rank divides the count
  by three;
- the shoulder has $$a = 0.34$$ over ranks 2,000 to 50,000.

At the bottom the curve runs flat, in steps. These are ties: 115,238 barcodes share a total of
1 UMI, so they share a height.

Who reads it: [barcodeRanks](knee/barcoderanks.md) (curvature, a chord or the inflection),
[dropEst](knee/dropest.md) (lagged slopes), [cellsweep](knee/cellsweep.md) (a second derivative)
and [alevin](knee/alevin.md) (a tangent). Cell Ranger draws its barcode-rank plot this way.

### The cumulative curve

Add up the totals as you go down the ranks: $$v_i = c_0 + c_1 + \dots + c_i$$, the UMIs held by the
top $$i + 1$$ barcodes. Plot the share $$v_i / v_{n-1}$$ against rank:

![The cumulative share of UMIs against log rank: the simulation coloured by kind, and PBMC 1k with an inset against rank itself]({{ '/assets/explained/rank-view-cumulative.png' | relative_url }})

Each step along the curve adds one barcode's total, $$v_i - v_{i-1} = c_i$$, so the slope of the
cumulative curve is the count itself. It rises steeply while the counts are large and flattens when
they become small. Because the counts only fall, it bends one way only: it is concave. 10x's cells
hold 90.6 % of PBMC 1k's UMIs, and everything after them adds the last tenth.

The figure draws it against log rank, where the cells' rise can be seen. Against rank itself (the
inset), the whole rise happens within the first 1,222 of 234,600 ranks. The rules that read this
curve use rank itself, over a window of the top barcodes, and the window decides where they land:
that is where the [next page](knee/index.md) begins.

Who reads it: Drop-seq's original analysis (Macosko et al. 2015) and, after it,
[dropbead](knee/dropbead.md), [UMI-tools](knee/umitools.md), [alevin-fry](knee/alevinfry.md) and
[zUMIs](knee/zumis.md).

### The histogram of log totals

Take $$u = \log_{10} t_b$$ for every barcode, cut the axis into bins and count the barcodes in
each. A log scale on the counts lets the small humps show:

![Histograms of log totals: the simulation stacked by kind, and PBMC 1k with 10x's cells in blue]({{ '/assets/explained/rank-view-density.png' | relative_url }})

Each kind is a hump, and between cells and empty droplets lies a valley. At the left the bars
stand apart: totals are whole numbers, so barcodes with 1, 2 or 3 UMIs sit at exactly 0, 0.30 and
0.48, with nothing in between. The histogram is the slope of the sideways curve, $$-dr/du$$, from
[above](#the-slope-is-the-histogram): the same information as the rank curve, differentiated.

Who reads it: the density family, which looks for the valley
([UMI-tools' density method](../methods/umitools/density.md),
[alevin's correction](../methods/alevin/initial-whitelist.md),
[Otsu's threshold](../methods/generic/otsu.md), [CellBender's priors](../methods/cellbender/prior.md),
a [kernel-density valley](../methods/generic/kde-valley.md)); and the mixture family, which fits
the humps as a sum of components ([Gaussian mixtures](../methods/generic/gmm.md)).

### All four at once

Here are the four drawings side by side, on a simulation you can change. Move a slider and watch
the same change in every drawing:

- Bring the two medians within a factor of ten of each other. On log-log axes the cliff becomes a
  bend, the cumulative curve loses its corner, and the histogram's valley fills in.
- Add empty droplets. The shoulder lengthens and the cells' share of the UMIs falls, while on
  linear axes the cells only shrink further into the corner.
- Try the nuclei-like preset: cells that hold only ten times as much as a droplet of soup, as in
  the spinal cord sample.

<div class="scd-widget" data-widget="views"></div>

## Where each family looks

| Family | What it reads |
|---|---|
| Rank and threshold | one point of the curve: a rank, or a count scaled from the top |
| [Knee geometry](knee/index.md) | the shape of $$r$$: where the curve bends |
| Density | its slope, $$-dr/du$$: the valley between the humps |
| Mixture | the same slope, fitted as a sum of components $$N_k f_k$$ |
| Test against ambient | not the curve but each droplet's content; the curve only chooses which droplets are surely empty |
| Classifier | features beyond the total: genes detected, the mitochondrial or unspliced share |

## Further reading

- Zheng et al. 2017, Massively parallel digital transcriptional profiling of single cells,
  *Nat Commun* 8:14049, [doi:10.1038/ncomms14049](https://doi.org/10.1038/ncomms14049). The
  Chromium system: beads loaded better than Poisson allows, cells loaded by Poisson.
- 10x Genomics,
  [Chromium Next GEM Single Cell 3′ Reagent Kits v3.1 user guide](https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/CG000204_ChromiumNextGEMSingleCell3_v3.1_Rev_D.pdf)
  (CG000204): the multiplet rate for each number of cells recovered.
- Macosko et al. 2015, Highly parallel genome-wide expression profiling of individual cells using
  nanoliter droplets, *Cell* 161:1202–1214,
  [doi:10.1016/j.cell.2015.05.002](https://doi.org/10.1016/j.cell.2015.05.002). Drop-seq, and
  the cumulative curve whose bend sets the number of cells.
- Lun et al. 2019, EmptyDrops: distinguishing cells from empty droplets in droplet-based
  single-cell RNA sequencing data, *Genome Biol* 20:63,
  [doi:10.1186/s13059-019-1662-y](https://doi.org/10.1186/s13059-019-1662-y). The barcode-rank
  plot, why the soup is information, and platelets that a cut on the total missed.
- Young & Behjati 2020, SoupX removes ambient RNA contamination from droplet-based single-cell RNA
  sequencing data, *GigaScience* 9:giaa151,
  [doi:10.1093/gigascience/giaa151](https://doi.org/10.1093/gigascience/giaa151). Where the
  soup comes from, and how to remove it from the cells.
- Janssen et al. 2023, The effect of background noise and its removal on the analysis of
  single-cell expression data, *Genome Biol* 24:140,
  [doi:10.1186/s13059-023-02978-x](https://doi.org/10.1186/s13059-023-02978-x). How much of each
  cell is background, in cells and in nuclei, and how much of that is soup.
- Fleming et al. 2023, Unsupervised removal of systematic background noise from droplet-based
  single-cell experiments using CellBender, *Nat Methods* 20:1323–1335,
  [doi:10.1038/s41592-023-01943-7](https://doi.org/10.1038/s41592-023-01943-7). The soup and
  chimeras in one model; its [preprint](https://doi.org/10.1101/791699) discusses the tail of
  one- and two-UMI barcodes.
- Dixit 2016, Correcting chimeric crosstalk in single cell RNA-seq experiments, bioRxiv,
  [doi:10.1101/093237](https://doi.org/10.1101/093237). How often amplification moves a molecule
  to another barcode.
- Griffiths et al. 2018, Detection and removal of barcode swapping in single-cell RNA-seq data,
  *Nat Commun* 9:2667, [doi:10.1038/s41467-018-05083-x](https://doi.org/10.1038/s41467-018-05083-x);
  and Farouni et al. 2020, Model-based analysis of sample index hopping reveals its widespread
  artifacts in multiplexed single-cell RNA-sequencing, *Nat Commun* 11:2704,
  [doi:10.1038/s41467-020-16522-z](https://doi.org/10.1038/s41467-020-16522-z). Reads that hop
  between libraries on a shared flow cell.
- Caglayan et al. 2022, Neuronal ambient RNA contamination causes misinterpreted and masked cell
  types in brain single-nuclei datasets, *Neuron* 110:4043–4056,
  [doi:10.1016/j.neuron.2022.09.010](https://doi.org/10.1016/j.neuron.2022.09.010).
- 10x Genomics,
  [Cell Ranger's cell-calling algorithm](https://www.10xgenomics.com/support/software/cell-ranger/latest/algorithms-overview/cr-gex-algorithm)
  and its
  [neutrophil tutorial](https://www.10xgenomics.com/support/software/cell-ranger/latest/tutorials/cr-tutorial-neutrophils).
- [Visualising calls](../guides/visualising.md): the package's own knee and density plots.

<script src="{{ '/assets/explained/widgets.js' | relative_url }}" defer></script>
