---
title: Knee geometry
parent: Explained
nav_order: 2
has_children: true
---

# Knee geometry
{: .no_toc }

Look at a [barcode-rank curve](../rank-curve.md) and you see at once where the cells end: the
curve bends and then falls off a cliff. To turn that glance into an algorithm, you have to say
what a bend *is*. Nine tools say it in nine ways. This page builds what they share. One
construction, the point farthest from a chord, explains most of them. One of its properties
explains why they disagree: the construction ignores the scale of the axes, but not the shape of
the curve.

1. TOC
{:toc}

## What is a bend? Three answers

Anyone can point to the bend in a curve; an algorithm has to say what a bend is. The tools in this
family give three answers:

<div class="scd-panels">
<figure>
<img src="{{ '/assets/explained/schematic/bend-chord.svg' | relative_url }}" alt="A curve, the dashed chord joining its ends, and the point of the curve farthest from the chord">
<figcaption><b>Farthest from the chord.</b> Join the curve's ends with a straight line; the bend is the point that strays furthest from it. dropbead, UMI-tools, alevin-fry, zUMIs, Kneedle and barcodeRanks 1.28 measure this.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/bend-curvature.svg' | relative_url }}" alt="A curve with a corner, a small circle hugging it at the corner and a much larger circle further along">
<figcaption><b>Where it turns hardest.</b> The point of greatest curvature, where the circle that hugs the curve is smallest. barcodeRanks up to 1.26 and cellsweep before 1.0.2 look for it; dropEst reads the slopes on either side.</figcaption>
</figure>
<figure>
<img src="{{ '/assets/explained/schematic/bend-tangent.svg' | relative_url }}" alt="A curve that creeps along and then shoots up, and the line from the origin that touches it where the upturn begins">
<figcaption><b>A tangent from the origin.</b> The line from the origin that just touches the curve, with the rest of the curve above it. alevin draws it on a cumulative curve of its own.</figcaption>
</figure>
</div>

The first answer is the most common, and most of this page is about it: what it measures, why it
ignores the scale of the axes but not the shape of the curve, and how the barcodes it is given
turn it into a threshold. Curvature and the tangent from the origin come after it.

## A knee is not a point of the data

The [previous page](../rank-curve.md#four-ways-to-draw-it) drew the totals four ways. Three of
those drawings carry a curve that bends: linear axes, log-log axes and the cumulative curve. (The
histogram has no chord to draw; it belongs to the density family.) Below, the cumulative curve is
drawn twice: against rank, as the tools draw it, and against log rank, as the previous page did.
In each drawing, join the curve's two ends with a straight line and mark the point farthest from
it. Each row is one drawing: on the left the simulation, where every barcode's kind is known, and
on the right PBMC 1k:

![The farthest point from the chord in four drawings, one per row: the simulation coloured by kind with its 1,500 cells marked, beside PBMC 1k]({{ '/assets/explained/knee-views.png' | relative_url }})

The rule is the same each time, and so are the data, but the knee moves. The simulation's first
1,500 barcodes are its cells, so there the right answer is known:

- both cumulative drawings stop exactly at the 1,500th barcode;
- the log-log drawing stops at the top of the bend, at 902, 598 cells short;
- linear axes run just past the cliff, to 1,524.

On PBMC 1k the four drawings give 1,450, 839, 1,565 and 1,212, against the 1,222 cells 10x
called. On the spinal cord nuclei they give 15,842, 2,578, 158,878 and 404, against 10x's 15,257:
a factor of 400 between the extremes.

A knee is a property of a drawing, not of the data. So a knee rule is two choices: how to draw
the curve, and how to find the bend in the drawing. Most of the disagreement in this family
comes from the first choice. The next two sections explain these numbers: where the farthest
point sits on any curve ([The chord and the parallel tangent](#the-chord-and-the-parallel-tangent)),
and why on the cumulative curve it is a threshold
([On the cumulative curve, a chord is a mean](#on-the-cumulative-curve-a-chord-is-a-mean)).

## The chord and the parallel tangent

Why a chord? A curve without a bend would lie along the straight line that joins its ends. The
bend is where the curve strays furthest from that line, so the rule measures each point's
distance from it.

Fix two points $$A$$ and $$B$$ on a curve and draw the chord between them. The distance of a
point $$P$$ from the chord is

$$d(P) = \frac{\lvert \det(B - A,\; P - A) \rvert}{\lVert B - A \rVert}$$

For two arrows $$u$$ and $$w$$, $$\det(u, w) = u_x w_y - u_y w_x$$ is the signed area of the
parallelogram they span, and half of it is the triangle they make. So the numerator is twice the
area of the triangle $$ABP$$, and the denominator is its base, which is the same for every $$P$$.
**The farthest point is the one that makes the largest triangle.**

![A curve with its chord, the farthest point, and the tangent there parallel to the chord; the same after stretching the axes]({{ '/assets/explained/knee-parallel.png' | relative_url }})

Three facts follow.

**The farthest point is where the curve runs parallel to the chord.** For a smooth curve
$$y(x)$$ and a chord of slope $$g$$, the vertical gap to the chord is $$h(x) = y(x) - y(x_A) - g\,(x - x_A)$$.
The perpendicular distance is $$h$$ times a constant, so it peaks where $$h'(x) = 0$$, that is
where $$y'(x) = g$$. The mean value theorem says such a point exists. A knee by chord distance is
the point whose local slope equals the average slope between the ends.

**It does not care about the scale of the axes.** Apply any invertible linear map $$M$$ to the
drawing: stretch the $$x$$ axis, squash the $$y$$ axis, normalise both to $$[0, 1]$$. Every
triangle's area is multiplied by the same $$\lvert \det M \rvert$$:

$$\det\big(M(B - A),\; M(P - A)\big) = \det M \cdot \det(B - A,\; P - A)$$

So the largest triangle stays the largest. In the right panel the distances, the triangle and
the direction of the perpendicular all change, but $$P$$ does not move. Several tools normalise
their axes first: Kneedle and alevin-fry to the unit square, and dropbead divides rank by 15,000.
That normalisation cannot move their knees.

**The chord decides where it lands.** The farthest point sits wherever the curve's slope matches
the chord's, and the chord's slope depends on its ends. On PBMC 1k's linear curve, a chord over
every barcode falls 0.24 UMIs per rank. The curve is that flat only after the cliff, so the
farthest point is rank 1,450, at the cliff's foot. A chord over the 1,174 barcodes with at least
1,000 UMIs, Kneedle's window, falls 47.64 UMIs per rank. The curve is that steep only among its
first barcodes, so the farthest point is rank 69, at the top:

![Two chords on the linear curve, simulated and PBMC 1k: a shallow chord over every barcode touches the curve at the foot of the cliff, a steep chord over the barcodes with at least 1,000 UMIs touches it at the top]({{ '/assets/explained/knee-chord-window.png' | relative_url }})

The drawing, the rule and the data are the same; only the ends differ. So the window, the set of
barcodes the chord spans, is part of the rule. What moves a knee is anything that changes the
curve or its ends: a logarithm, a cumulative sum, or a different window. Rescaling never does.

## On the cumulative curve, a chord is a mean

The most common drawing in this family is the cumulative one, with points $$P_i = (i, v_i)$$ and
$$v_i = c_0 + \dots + c_i$$: the UMIs held by the top $$i + 1$$ barcodes.

Start with ten barcodes, whose counts are 100, 90, 80, 10, 5, 4, 3, 2, 1 and 1. Their cumulative
counts climb from 100 to 296. The chord from the first point to the last climbs 196 UMIs over 9
ranks, 21.78 per rank, which is the mean of the last nine counts. Now follow the curve's height
above the chord, $$h_i = (v_i - v_0) - 21.78\, i$$:

| barcode $$i$$ | count $$c_i$$ | cumulative $$v_i$$ | height above the chord $$h_i$$ |
|---|---|---|---|
| 0 | 100 | 100 | 0 |
| 1 | 90 | 190 | 68.2 |
| 2 | 80 | 270 | **126.4** |
| 3 | 10 | 280 | 114.7 |
| 4 | 5 | 285 | 97.9 |
| 5 | 4 | 289 | 80.1 |
| 6 | 3 | 292 | 61.3 |
| 7 | 2 | 294 | 41.6 |
| 8 | 1 | 295 | 20.8 |
| 9 | 1 | 296 | 0 |

Each step adds the barcode's count and takes away the chord's 21.78. So the height rises at
barcodes 1 and 2, whose counts beat 21.78, and falls from barcode 3 on, whose count does not. The
farthest point is barcode 2, the last one above the mean, and UMI-tools' own function picks the
same one.

The same holds for any chord. Take one from $$P_a$$ to $$P_b$$. Its slope is

$$g = \frac{v_b - v_a}{b - a} = \frac{c_{a+1} + \dots + c_b}{b - a}$$

That is the **mean count of the barcodes in the window**. The gap above the chord is
$$h_i = (v_i - v_a) - g\,(i - a)$$, and from one barcode to the next it changes by

$$h_i - h_{i-1} = c_i - g$$

The counts are sorted in decreasing order. So $$h$$ rises while $$c_i > g$$, and falls from the
first barcode with $$c_i \le g$$. It peaks at the last barcode above $$g$$:

> On a cumulative curve, the point farthest from a chord is **the last barcode whose count
> exceeds the mean count of the window**. A chord rule on this curve is a threshold in disguise.

Here is that identity at work in dropbead's rule, on PBMC 1k:

![dropbead's cumulative curve of the top 15,000 barcodes; its height above the diagonal; and the counts against the window's mean]({{ '/assets/explained/knee-mean.png' | relative_url }})

Every tool that draws the cumulative curve therefore computes a mean, and its choice of window
decides which mean. The identity holds exactly, pass by pass, against each tool's own code (to
the last barcode, on both samples):

| Tool | Window | PBMC 1k: mean | cells | nuclei: mean | cells |
|---|---|---|---|---|---|
| [dropbead](dropbead.md) | the top 15,000 | 633 | 1,217 | 4,325 | 4,506 |
| [UMI-tools](umitools.md), [alevin-fry](alevinfry.md), first pass | every barcode with a count | 43 | 1,565 | 84 | 158,878 |
| [zUMIs](zumis.md) | barcodes with at least 100 | 6,761 | 594 | 614 | 15,092 |

(dropbead's line starts at the origin, so its mean includes the first barcode;
[its page](dropbead.md) has the detail.)

Each row is easy to read once you know it is a mean:

- **dropbead's 15,000** is mostly empty droplets on PBMC 1k, so the mean is low and the cut lands
  at the cliff. On the nuclei the 15,000 are nearly all nuclei. The mean is that of an average
  nucleus, and the rule keeps only the nuclei above average: 4,506 of 15,257.
- **zUMIs' floor of 100** removes nearly all of PBMC 1k's empty droplets. The window is almost
  only cells, and the rule keeps the cells above the average cell: 594, about half. On the
  nuclei the floor lets the whole ambient plateau in (158,149 barcodes), and the mean of 614
  lands near 10x's call.
- **Every barcode** puts the stray barcodes in the window. On PBMC 1k the mean of 43 still cuts at
  the cliff. On the nuclei, the mean of 84 sits below the ambient plateau, so the cut lands at
  the second cliff.

Try it below:

- **Switch the drawing.** On the nuclei, the cumulative drawing over every barcode puts the knee
  at the second cliff, and the log-log drawing near the top of the bend.
- **Change the window.** "≥ 100 UMIs" moves the cumulative knee from the second cliff to the
  first. In the cumulative drawing the readout gives the window's mean and the last barcode above
  it, which is always the farthest point.
- **Stretch the $$y$$ axis.** The point never moves.

<div class="scd-widget" data-widget="chord" data-pbmc="{{ '/assets/explained/curves/pbmc.json' | relative_url }}" data-nuclei="{{ '/assets/explained/curves/nuclei.json' | relative_url }}"></div>

## Moving the window: fixed points

One pass over every barcode puts the stray barcodes in the window. UMI-tools and alevin-fry
therefore refit: find the knee $$k$$, redraw the curve over the first $$3k$$ barcodes (alevin-fry:
$$5k$$), find the knee again, and repeat until it stops moving. Here is that loop on the curve.
Each pass takes a window from rank 1 (the bar) and finds its knee (the dot); the next window is
three times that knee:

![The refit loop on the curve: each pass's window as a bar and its knee as a dot, on the simulation and on the spinal cord nuclei]({{ '/assets/explained/knee-loop.png' | relative_url }})

- **On the simulation** the first pass, over every barcode, finds exactly the 1,500 cells. Its
  next window holds three times as many barcodes, two-thirds of them empty droplets, and that
  window's mean lies above the smallest cells. The loop sheds them and settles at 1,373.
- **On the nuclei** the first pass stops at the second cliff, 158,878. The windows then shrink
  pass by pass, the knee walks up through the bend, and after 24 passes it stops at 3,554.

To say where a loop goes without running it, write $$f(m)$$ for the knee of the first $$m$$
barcodes. The loop is the iteration

$$k_{t+1} = f(c\,k_t), \qquad c = 3 \text{ or } 5$$

and it stops at a fixed point $$k^\ast = f(c\,k^\ast)$$. By the identity of the last section,
that is a self-consistent cell set: **the cells are exactly the barcodes above the mean count of
the top $$c$$ times as many barcodes.**

To see where an iteration goes, plot the map $$k \mapsto f(ck)$$ against the diagonal and bounce
between them: a cobweb diagram. Where the map crosses the diagonal from above there is a stable
fixed point; where it crosses from below, an unstable one. The first panel shows how to read one,
on a made-up map:

![How to read a cobweb on a made-up map, then cobweb diagrams of the refit loop on PBMC 1k with multiplier 3 and on the spinal cord nuclei with multipliers 3 and 5]({{ '/assets/explained/knee-cobweb.png' | relative_url }})

- **PBMC 1k, ×3.** The map is almost flat. Whatever the window, its knee lands close to the
  cliff, so the loop settles in a few passes: 1,565, 1,126, 1,097, 1,090, then 1,089.
- **The nuclei, ×3 (UMI-tools).** The map has one fixed point, near 3,570. From 158,878 the knee
  falls pass by pass, through the first cliff and into the nuclei, and settles after 24 passes at
  3,554 cells.
- **The nuclei, ×5 (alevin-fry).** The map crosses the diagonal three times. There are stable
  points near 10,400 and 155,000, with an unstable one near 91,000 between them. 158,878 lies
  beyond the unstable point, so the loop stays at the second cliff and ends at 154,250. Had it
  started anywhere below about 91,000, it would have settled at 10,390. The dotted path starts at
  50,000.

A model curve explains the difference. Suppose that over a stretch the counts fall as a power of
rank, $$c_i \propto i^{-a}$$ with $$0 < a < 1$$: on log-log axes, a straight stretch of slope
$$-a$$. Three steps take it to the knee:

1. **The mean of a window.** The top $$m$$ counts add up to about
   $$\int_0^m x^{-a}\,dx = m^{1-a}/(1-a)$$, so their mean is $$m^{-a}/(1-a)$$: the window's last
   count, $$c_m$$, divided by $$1 - a$$.
2. **Who is above it.** Barcode $$i$$ beats that mean when $$i^{-a} > m^{-a}/(1-a)$$, that is when
   $$i < m\,(1-a)^{1/a}$$.
3. **So the knee is a fixed share of the window:** $$f(m) \approx \rho(a)\, m$$, with
   $$\rho(a) = (1-a)^{1/a}$$.

The loop multiplies the knee by $$c\,\rho(a)$$ at every pass. It moves down the curve where
$$c\,\rho(a) > 1$$, and back up where $$c\,\rho(a) < 1$$:

| local slope $$a$$ | share above the mean, $$\rho(a)$$ | ×3: $$3\rho(a)$$ | ×5: $$5\rho(a)$$ |
|---|---|---|---|
| 0.05 | 0.358 | 1.08 | 1.79 |
| 0.17 | 0.334 | 1.00 | 1.67 |
| 0.3 | 0.305 | 0.91 | 1.52 |
| 0.5 | 0.25 | 0.75 | 1.25 |
| 0.65 | 0.199 | 0.60 | 0.99 |
| 0.8 | 0.134 | 0.40 | 0.67 |

As $$a$$ shrinks towards 0, $$(1-a)^{1/a}$$ rises towards $$1/e \approx 0.37$$ (the limit that
defines $$e$$), and it falls as $$a$$ grows. So no stretch flatter than $$a = 1$$ keeps more than
37 % of a window above its mean.

![The share of a window above its mean, against the local slope of the curve, with the critical slopes of multipliers 3 and 5]({{ '/assets/explained/knee-powerlaw.png' | relative_url }})

Three consequences follow.

- **On a gentle bend the multiplier must exceed $$e$$.** $$\rho(a)$$ is below $$1/e$$ for every
  slope $$a < 1$$. So with $$c \le e \approx 2.72$$ the knee shrinks along any stretch flatter than
  $$a = 1$$, and only a cliff can hold it. On the nuclei the loop collapses to a handful of
  barcodes for every multiplier below 2.70. A step holds any multiplier above 1: with $$K$$ cells
  of $$C$$ UMIs and nothing below them, the mean of the top $$cK$$ is $$C/c$$. PBMC 1k's cliff is
  close to a step, and there the loop holds down to 2.05. UMI-tools' 3 is just above $$e$$.
- **A larger multiplier needs a steeper bend to stop it.** A stable fixed point sits where the
  curve steepens past the critical slope $$a^\ast$$, where $$c\,\rho(a^\ast) = 1$$:
  - with ×3, $$a^\ast = 0.17$$, so the nuclei's gentle bend is enough;
  - with ×5, $$a^\ast = 0.65$$, which the bend reaches only further down (near 10,400) and the
    second cliff easily.
- **On a sharp cliff the multiplier hardly matters.** PBMC 1k's cliff is so steep that the map is
  almost flat. Any window from 3,000 barcodes to all of them gives a knee between 1,081 and
  1,565. Every whole multiplier from 3 to 8 settles between 1,089 and 1,174 cells. A gradual bend
  is the opposite: the map runs along the diagonal, and the multiplier decides. On the nuclei the
  same multipliers end anywhere from 3,554 to 158,878.

The power law is a local model; the real window's mean includes every barcode above it. The
maps in the figures are computed on the real curves and show the same structure.

Try it below:

- **Change the multiplier** and watch fixed points appear, merge and vanish.
- **Drag the first knee** to start the loop somewhere else.
- **Switch to PBMC 1k** for a flat map, where every multiplier settles near the cliff.

(The widget runs UMI-tools' form of the loop for every multiplier. [alevin-fry's](alevinfry.md)
differs by a barcode or two, and its page draws every multiplier at once.)

<div class="scd-widget" data-widget="cobweb" data-sample="nuclei" data-pbmc="{{ '/assets/explained/curves/pbmc.json' | relative_url }}" data-nuclei="{{ '/assets/explained/curves/nuclei.json' | relative_url }}"></div>

## Linear and log-log drawings

The parallel tangent, and the window that sets the chord, explain the tools on the other two
drawings.

![Left: the linear curve of barcodes with at least 1,000 UMIs, its chord, and the farthest point at rank 69. Right: barcodeRanks' chord on the log-log curve, with its knee at 845 cells]({{ '/assets/explained/knee-linear-loglog.png' | relative_url }})

- **On linear axes** ([Kneedle](kneedle.md)), the window is the barcodes with at least 1,000
  UMIs, so the chord is steep and its farthest point is rank 69, at the top of the bend. Kneedle
  does not take that point itself. It scales both axes to the unit square, takes each point's
  height above the diagonal, and keeps the first maximum of that height whose fall to the next
  minimum beats a threshold set by its sensitivity. It stops at rank 321, still far above the
  cliff.
- **On log-log axes** ([barcodeRanks](barcoderanks.md) 1.28), the chord runs from the plateau to
  the cliff, and the tangency condition reads $$d \log c / d \log r = g$$: the curve's local
  slope, read on [the previous page](../rank-curve.md#log-log-axes) as an elasticity, matches the
  chord's average slope. That happens near the top of the cliff: 845 cells on PBMC 1k.

So a knee's place depends on the drawing and the window together. On log-log axes, a chord from
the plateau to the cliff finds the top of the bend. On linear axes, a short, steep window finds
the top, and a long, shallow one the foot of the cliff. On the cumulative curve the rule is a
threshold at the window's mean, which lands at the foot of the cliff when the window holds the
empty droplets.

## Curvature and slopes

The textbook knee is the point of greatest curvature:

$$\kappa = \frac{y''}{(1 + y'^2)^{3/2}}$$

which is most negative where a falling curve bends hardest. It has two problems the chord does
not have.

**It depends on the aspect ratio.** Stretch $$y$$ by $$\lambda$$. Then $$y'$$ and $$y''$$ are
multiplied by $$\lambda$$, and

$$\kappa_\lambda = \frac{\lambda\, y''}{(1 + \lambda^2 y'^2)^{3/2}}$$

The factor $$\lambda^2$$ inside the denominator moves the extremum. Scaling both axes by the
same factor is harmless: it divides $$\kappa$$ by the factor everywhere, which is why the base of
the logarithm does not matter. Stretching one axis is not harmless. A curvature knee is a
property of the plot's shape, not only of the curve.

**It amplifies noise.** Curvature needs a second derivative, and from points that means a second
difference, $$(y_{i+1} - 2y_i + y_{i-1}) / h^2$$. If each point carries independent noise of
standard deviation $$\sigma$$, the three terms' variances add up to $$(1 + 4 + 1)\,\sigma^2$$, so
the second difference has a standard deviation of $$\sqrt{6}\,\sigma / h^2$$: the closer the
points, the larger the noise. On PBMC 1k's log-log curve, the curvature taken straight from the
points ranges from −2,309 to 3,090. Taken from a smoothing spline it ranges from −8.2 to 3.7, and
only then does the bend stand out:

![barcodeRanks' smoothing spline on PBMC 1k, and the curvature from the raw points against the curvature from the spline]({{ '/assets/explained/knee-curvature.png' | relative_url }})

Every curvature rule is therefore also a smoothing rule, and the smoothing is part of the
answer:

- **[barcodeRanks](barcoderanks.md) 1.0–1.26** fits a smoothing spline with 20 degrees of
  freedom to the log-log curve between the plateau and the cliff, and takes its least curvature:
  960 cells on PBMC 1k. On the nuclei, the steepest point it brackets is the second cliff, so
  the bend it finds is that one's: 96,857.
- **[cellsweep](cellsweep.md) to 1.0.1** smooths log counts with a Gaussian of two ranks, against
  *linear* rank, and takes the most negative second derivative. On a linear rank axis the
  sharpest change of slope lies among the first few barcodes, so the cut falls at rank 2 on both
  samples.
- **[dropEst](dropest.md)** smooths by taking slopes over a lag: 5 % of all barcodes. On a raw
  matrix that is 11,730 ranks for PBMC 1k, nine times the number of cells. A chord that long
  spreads the cliff's drop over ten thousand barcodes of shoulder and is not steep; the steepest
  one is the stray barcodes' step from 2 UMIs to 1, deep in the tail, and the estimate is
  125,227.

A related point is the **inflection**: the steepest point of the cliff, where the log-log slope
is least. It marks the middle of the cliff, not its top. barcodeRanks reports it beside its knee
(1,264 cells on PBMC 1k with 1.30's definition).

## A tangent from the origin

[alevin](alevin.md) draws the log of the cumulative counts of its top barcodes, summed from the
smallest up. Read from left to right, each step adds one more barcode, smallest first, so the
cells come last and make the curve shoot up at its right-hand end. alevin takes the line from the
origin that touches this curve with every later point on or above it, and that line meets the
curve where the upturn begins:

![The tangent from the origin to alevin's curve on PBMC 1k, and the counts against the threshold the tangent amounts to, on PBMC 1k and the nuclei]({{ '/assets/explained/alevin-tangent.png' | relative_url }})

At the touching point the curve's slope equals its average slope from the origin,
$$y'(j) = y(j)/j$$: the same parallel-tangent idea, with the origin as one end of the chord. It
finds 1,362 cells on PBMC 1k and 1,140 on the nuclei. alevin then corrects the count with a valley
in the density of log counts, which belongs to the density family.

## The family in one table

| Tool | Drawing | Barcodes on it | Quantity | Which point | Refit |
|---|---|---|---|---|---|
| [dropbead](dropbead.md) | cumulative share against rank / 15,000 | the top 15,000 | height above the diagonal | the first maximum | no |
| [UMI-tools](umitools.md) | cumulative counts against rank | every barcode with a count | distance from the chord | the first maximum | $$\times 3$$ until it settles |
| [alevin-fry](alevinfry.md) | cumulative counts, both axes scaled to end at 1 | every barcode with a count | distance from the chord | the last maximum | $$\times 5$$ until it settles |
| [zUMIs](zumis.md) | cumulative reads against rank | at least 100 reads | height above the chord (inflection's UIK) | the first extremum | no |
| [Kneedle](kneedle.md) | counts against rank, scaled to the unit square | at least 1,000 | difference from the diagonal | a maximum its walk accepts | the sensitivity is searched instead |
| [cellsweep](cellsweep.md) | log counts against rank (to 1.0.1); counts against rank (1.0.2) | more than 10 | second derivative; Kneedle | the most negative; the walk's last | no |
| [barcodeRanks](barcoderanks.md) | log counts against log rank, one point per run of ties | more than 100 | curvature (to 1.26), chord (1.28), a window traced along the curve (1.30) | least curvature; farthest above the chord; smallest gap | no |
| [dropEst](dropest.md) | log counts against log rank | every barcode | slopes over a lag | the steepest before the longest convex run | no |
| [alevin](alevin.md) | log cumulative counts, from the smallest | the top barcodes | the tangent from the origin | the first tangent | a density correction follows |

![Where each rule stops on PBMC 1k and on the spinal cord nuclei, against 10x's call]({{ '/assets/explained/knee-landing.png' | relative_url }})

On PBMC 1k most rules stop within a factor of two of 10x's call. The exceptions are rules whose
drawing gives the top barcodes the most room: Kneedle (321), zUMIs (594) and cellsweep's second
derivative (2). dropEst's lag is the other exception, and overshoots. On the nuclei the rules
spread over five orders of magnitude, from 2 to 181,638 cells. The
[comparison of the families](../../overview/families.md#the-farthest-point-from-a-chord) gives
the same numbers as tables.

## What to take away

- **A knee belongs to a drawing.** Choose the drawing (linear, log-log, cumulative) and you have
  mostly chosen the knee. On the simulation only the cumulative drawings find its 1,500 cells.
- **The farthest point from a chord is where the curve runs parallel to it,** so the chord's ends
  decide where it lands: a long, shallow chord finds the foot of the cliff, a short, steep one the
  top of the bend. Rescaling the axes never moves it; logarithms, cumulative sums and other
  windows do.
- **On the cumulative curve, the rule is a threshold:** the last barcode above the window's mean.
  The window (the top 15,000, at least 100, or every barcode) decides where it lands.
- **Refitting turns the rule into a map, and its fixed points are the answer.** On a sharp cliff
  the map is flat and every refit agrees. On a gradual bend the map runs along the diagonal, and
  the multiplier decides.
- **Curvature depends on the aspect ratio and amplifies noise.** Every curvature rule is also a
  smoothing rule.

## Further reading

- Satopää, Albrecht, Irwin & Raghavan 2011, Finding a "Kneedle" in a haystack: detecting knee
  points in system behavior, *ICDCS Workshops* 166–171,
  [doi:10.1109/ICDCSW.2011.20](https://doi.org/10.1109/ICDCSW.2011.20).
- Christopoulos 2016, Introducing Unit Invariant Knee (UIK) as an objective choice for elbow
  point in multivariate data analysis techniques, *SSRN*,
  [doi:10.2139/ssrn.3043076](https://doi.org/10.2139/ssrn.3043076).
- Smith, Heger & Sudbery 2017, UMI-tools: modeling sequencing errors in Unique Molecular
  Identifiers to improve quantification accuracy, *Genome Res* 27:491–499,
  [doi:10.1101/gr.209601.116](https://doi.org/10.1101/gr.209601.116).
- Lun et al. 2019, EmptyDrops, *Genome Biol* 20:63,
  [doi:10.1186/s13059-019-1662-y](https://doi.org/10.1186/s13059-019-1662-y): barcodeRanks'
  knee and inflection.
- [Same idea, different tools](../../overview/families.md) and
  [Reads, UMIs, ties and rounding](../../overview/arithmetic.md): the details that move a call
  within the family.

<script src="{{ '/assets/explained/widgets.js' | relative_url }}" defer></script>
