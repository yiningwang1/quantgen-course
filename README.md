# Quantitative Genetics: Graduate Short Course

Course website with lecture slides, R labs and problem sets.

## Layout

```
index.html          course home page
style.css           styles
lectures/           lecture slides (PDF)
labs/               R lab scripts
problem-sets/       problem sets (PDF)
.nojekyll           tells GitHub Pages to serve files as they are
```

## Publish with GitHub Pages

1. Create a new **public** repository on GitHub (for example `quantgen-course`).
2. Upload everything in this folder to the repository (on github.com: **Add file > Upload files**, drag the contents in, then **Commit changes**).
3. Go to **Settings > Pages**. Under **Build and deployment**, choose **Deploy from a branch**, branch `main`, folder `/ (root)`, and click **Save**.
4. After a minute the site is live at `https://<your-username>.github.io/<repository-name>/`.

## Posting a new lecture

1. Copy the PDF into `lectures/` and the R script into `labs/`.
2. In `index.html`, find that lecture's row in the table and replace "to be posted" with links, copying the Lecture 1 row.
3. Commit. The site updates within a minute or two.
