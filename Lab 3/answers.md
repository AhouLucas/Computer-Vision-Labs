# Lab 3: Answers

> Formulas in `code` are written in LibreOffice Math syntax: in Writer, use *Insert > OLE Object > Formula Object* and paste them.
> All numbers come from one run of `lab3.ipynb` (random seed 0), the same run as the figures in `answer_figures/`.

---

## Question 1

**Steps:**
1. Extract and match features in the two images.
2. For each match, add two rows to the matrix A.
3. Compute `A^T A`.
4. Find the eigenvector of `A^T A` with the smallest eigenvalue.
5. Rearrange this 9-vector h into the 3×3 matrix H.

**Why the smallest eigenvalue:** we want h that minimizes `ldline A h rdline ^2` with `ldline h rdline = 1`.
If h is an eigenvector, `A^T A h = %lambda h`, so `ldline A h rdline ^2 = h^T A^T A h = %lambda`.
The error is therefore equal to the eigenvalue, and the smallest eigenvalue gives the smallest error.
The other eigenvectors give a larger error, so they are not interesting.
(Without noise, the smallest eigenvalue is about 0 and the next one is about 58.)

---

## Question 2

The error stays small up to about **0.5 pixel** of noise (error ≈ 0.01). At 1 pixel, the error jumps to about 1.

**Many points are better.** With noise = 0.5, the error is 0.39 with 4 points, 0.011 with 100 points and 0.003 with 1000 points.
With more points the noise averages out. With only 4 points, H fits the points exactly, so all the noise goes into H.

(Note: the jump at 1 pixel is mostly caused by using raw pixel coordinates in A, which makes the system badly conditioned. Normalizing the points first fixes it.)

![](answer_figures/q2_noise.png)
![](answer_figures/q2_num_points.png)

---

## Question 3

**Almost none.** With only 1 outlier out of 100 points, the error goes from 0.01 to about 6.

We minimize `ldline A h rdline ^2`, a **sum of squared** errors. A point that is 100 pixels off counts roughly 10 000 times more than a point that is 1 pixel off.
So a few outliers dominate the sum, and the solution moves to reduce their error instead of fitting the good points.
In our test, 5 outliers made up 99.8 % of `ldline A h rdline ^2` (computed with the true H).

![](answer_figures/q3_outliers.png)

---

## Question 4

About **200 to 500 iterations**. Fraction of runs with an error below 0.1 (out of 50 runs):

| niter | 20 | 50 | 100 | 200 | 500 |
|---|---|---|---|---|---|
| success rate | 18 % | 42 % | 56 % | 88 % | 98 % |

In theory, the probability that the 4 random matches are all inliers is
`w = {50} over {100} cdot {49} over {99} cdot {48} over {98} cdot {47} over {97} approx 0.059`,
so about 17 iterations on average, and `N = {ln(0.01)} over {ln(1 - w)} approx 76` iterations for 99 % probability.
In practice a few more are needed, because 4 correct but noisy points can still give an inaccurate H.

![](answer_figures/q4_niter.png)

---

## Question 5

In least squares, every point pulls on the solution, so outliers pull it away from the correct one.

In RANSAC, H is computed from only 4 points, and all the other points only **vote** for it (inlier or not).
An outlier cannot pull the solution, it just does not vote. As soon as one sample of 4 contains only inliers, its H gets the most votes and wins.
Then H is recomputed from the inliers only.

![](answer_figures/q5_plain_vs_ransac.png)

---

## Question 6

- **img1 / img2** (flat wall): 691 / 1000 inliers. The overlap is good, similar to Fig. 2.
- **books1 / books2**: 416 / 1000 inliers. Only one plane is aligned (the cover of *Digital Image Processing*). The other books appear twice, because a homography is only valid for one plane.

Yes, we can exploit the other regions: many of the rejected matches are correct matches on the other planes.
We can run RANSAC again on these matches to find the homography of the next plane, and so on (one homography per plane).

![](answer_figures/q6_img1_img2.png)
![](answer_figures/q6_books.png)

---

## Question 7

**Similarities:** both build a linear system from the matches (`A h = 0` and `B f = 0`), minimize its squared norm with norm 1, take the eigenvector of the smallest eigenvalue, and reshape it into a 3×3 matrix.

**Differences:**
- For F, a match gives **1 equation** (`x_b^T F x_a = 0`), for H it gives **2**. So F needs at least 8 matches, H only 4.
- The rows of the matrices are different.
- For H, a point is mapped to a point. For F, a point is only mapped to a line (the epipolar line).
- F needs the points to be normalized to give good results.

---

## Question 8

**Almost none.** With normalization, the error goes from 0.04 with no outliers to 0.54 with 1 outlier (the maximum possible error is `sqrt{2} approx 1.41`).

**Normalization makes a big difference without outliers:** the error is 0.04 with normalization and 0.51 without.
Without normalization, the columns of B have very different sizes (from 1 to about 10 000), which makes the system very sensitive to noise.
With outliers, both versions give bad results.

![](answer_figures/q8_outliers_normalization.png)

---

## Question 9

About **2000 to 5000 iterations** (fraction of runs with an error below 0.2: 43 % at 2000, 57 % at 5000).
For homographies, 200 to 500 iterations were enough.

The difference is that we need **8 inliers in a sample instead of 4**, which is much less likely:
`w = prod from{i=0} to{7} {50 - i} over {100 - i} approx 0.0029`, about 20 times smaller than for H (0.059).
In theory this gives 347 iterations on average and 1594 for 99 % probability.

It is even harder in practice because the inlier test is weaker: a point only has to be close to a line, so some outliers pass the test, and a wrong F can get as many inliers as the right one.

![](answer_figures/q9_niter.png)

---

## Question 10

The fraction of inliers depends a lot on the pair of images:

| pair | inliers |
|---|---|
| books1 / books2 | 930 / 1000 (93 %) |
| desk1 / desk2 | about 300 / 817 (35 %) |
| notredame1 / notredame2 | 57 / 1000 (6 %) |

For desk, the inlier matches look correct (almost all lines are parallel).
For Notre Dame, there are **obvious mismatches classified as inliers**, for example a point on the façade matched to a person in the crowd, and repeated windows matched to the wrong copy.
They are kept because F only checks that a point is close to its epipolar line, so a wrong match that happens to lie along this line is accepted.

![](answer_figures/q10_desk_inliers.png)
![](answer_figures/q10_notredame_inliers.png)

---

## Question 11

**Yes, approximately.** We fit a plane to the 3D points of each standing book and measure the angle between the two planes, for different focal lengths:

| focal (pixels) | 300 | 500 | 700 | 800 | 1000 | 1500 | 2000 |
|---|---|---|---|---|---|---|---|
| angle | 91° | 86° | 89° | 91° | 97° | 110° | 121° |

The angle is 90° for a focal length of about **750 pixels**.
It is only a rough estimate: below 700 pixels the angle barely changes (86° to 91°), and it reaches 90° again near 300 pixels.

![](answer_figures/q11_angle_vs_focal.png)

---

## Question 12

**Very sensitive.** We ran RANSAC 4 times on each pair and compared the estimated F matrices (0 = identical, 1.41 = unrelated):

| pair | inliers | difference between runs |
|---|---|---|
| books1 / books2 | 93 % | 0.003 |
| desk1 / desk2 | 35 % | 0.06 |
| notredame1 / notredame2 | 6 % | 0.40 |
| img1 / img2 (flat wall) | 75 % | 0.58 |

- It works well when the scene has depth (several surfaces at different angles) and the images overlap a lot (books, desk).
- It fails for Notre Dame: very different viewpoints and a repetitive façade give few correct matches.
- **It cannot handle flat scenes.** When all points are on one plane, many different F fit all the matches equally well. So F, the camera motion and the 3D points change from one run to the next, even with many inliers. For flat scenes, a homography should be used instead.

---

## Question 13

- **Calibrate the camera**, to know the real focal length and image center. A wrong focal length deforms the whole reconstruction (Question 11).
- **Use more than two images** and combine the reconstructions of several pairs. This gives more points and averages out the errors.
- **Refine the result** by minimizing the reprojection error of all points and cameras together (bundle adjustment), starting from our F and 3D points.
- **Choose good image pairs:** enough distance between the cameras, a scene with depth, and few repetitive patterns.
