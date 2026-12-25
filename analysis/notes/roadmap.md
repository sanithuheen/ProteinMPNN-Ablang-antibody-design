# UIRJ roadmap: converge, freeze, close

Written 5 Dec 2026, after the matched decode-loop run landed. This supersedes `push-plan.md`,
which was written when both blockers were still open.

## The shape of it

Kiran wants to close teams soon. The nearest IEEE deadline with a good scope fit is CIBCB on
2 April 2027. Those two facts look like a conflict and are not, because closing the team and
submitting the paper are different events. The team's work ends when the paper is frozen and
submission-ready. One named person submits it in April. That is how most of these run, and it
means nobody has to choose between a rushed January venue and a team held open for four months.

So the target is not a submission date. It is a freeze date.

**Proposed freeze: Friday 19 December 2026.** Paper complete, statistics repaired, figures and
references in, every author decision made and recorded. After that the team closes and one owner
carries it to CIBCB.

## Why not just submit in January

EMBC 2027 closes 24 January, which is the only IEEE conference deadline inside the window. Two
problems, either of which is enough on its own. Its format is 4+1 pages, four pages of technical
content plus one page of references, and this paper is an eight-page paper with seven tables, so
it would have to lose most of itself. And the 2027 theme is translating healthcare innovation
with industry, aimed at biomedical engineers, so a computational antibody-design method paper is
fighting the scope. Submitting there trades the paper's substance for a date.

A rolling IEEE journal, TCBB, is the other way to finish fast: submit in late December and the
team closes immediately. The catch is that a revise-and-resubmit would arrive in February or
March and need authors who have dispersed. Worth considering only if Kiran is willing to own the
revision herself.

## Three decisions that block other people's work

These are Kiran's, and they are the real critical path. Each one gates writing that cannot start
until it is answered.

| # | Decision | Why it blocks | Who |
|---|---|---|---|
| D1 | Lead with the CDR-H3 interface mechanism, or with the humanness number | Sets the abstract, the intro and the Results order. Blocks the most writing of the three | Kiran, authors |
| D2 | AbNatiV stays or goes | Used five times in the text, cited zero times. If it stays it needs Methods and Results; if it goes it needs five deletions | Kiran |
| D3 | AbMPNN arm stays or goes | 93/100 and 90/100 of its refolds are low confidence, and that is not in the paper. If the arm stays, that fact has to appear | Kiran, who said on 28 Nov she would circle back |

D1 is the one worth pushing. The argument for leading with the mechanism is in
`proposed-framing.md`, and the reason it matters beyond taste is that it turns the two-system
sample from the paper's biggest weakness into a non-issue: a mechanism shown in two systems is a
mechanism, whereas an effect size averaged over two systems is a small sample.

## Work queue, in dependency order

### Done, do not redo

- Matched decode-loop OASis run. The gain holds and is slightly larger: 9NH7 heavy +23.2 points
  against +22.1, 9NFU heavy +20.5 against +20.0, 9NFU light +18.1 against +17.4. Kiran's second
  main-conference blocker is closed. Environment certified against the published numbers to six
  decimal places.
- Contact-cutoff sensitivity. The identical statistic across the three cutoffs is correct
  arithmetic, not an uncomputed cell. No re-run needed.
- Per-loop contact breakdown, the mechanism result. 96% of lost contacts on 9NH7 sit in CDR-H3.
- All of Tables 1, 3 and 6 reproduce exactly from the raw per-design data.
- Reference list, 60 entries, 50 verified.
- Four figures with captions.
- The per-residue ablation contradiction: a denominator mismatch, and Table 7 is the correct one.

### Must happen before freeze

| # | Item | Owner | Blocked by |
|---|---|---|---|
| 1 | Table 7: drop the p column, report separation and effect sizes | whoever owns the stats | nothing, text is written |
| 2 | Apply the same convention to the new matched-run numbers | same | item 1 |
| 3 | Noninferiority margin: one sentence saying 7.1% is defined at the 5.0 Å cutoff | same | nothing |
| 4 | Soften the Spearman wording, keep the tie caveat next to it | same | nothing |
| 5 | Write the per-loop mechanism result as its own Results subsection | lead author | D1 |
| 6 | Abstract and intro rewrite | lead author | D1 |
| 7 | AbNatiV: add Methods and Results, or make five deletions | lead author | D2 |
| 8 | AbMPNN: add the low-confidence counts, or remove the arm | lead author | D3 |
| 9 | Merge the four Limitations passages into one section | Edward, on sign-off | D1 |
| 10 | References into the document | Edward | nothing |
| 11 | Figures into the document | Edward | nothing |
| 12 | Typo and template pass, 15 items listed | Edward | last |

Items 1 through 4 and 10 through 12 need no decisions and can start now. Items 5 through 8 are
all waiting on D1 to D3, which is why those three answers are worth more than anything else on
this page.

### Explicitly out of scope

Saying this plainly so nobody spends December on it.

- **AF3 refolding.** Access was never confirmed and Jacob's tasks moved to Isabella. It does not
  fit the window. Under the mechanism framing it becomes the sharpest next experiment rather than
  a hole, and it belongs in Future Work.
- **Refolding the ablation designs and rerunning contacts.** This would test whether sparing
  CDR-H3 keeps the humanness gain without the interface cost, which would turn the paper's
  conclusion from a caution into a fix. It is the most interesting thing left undone. It needs
  roughly 800 ESMFold folds through a public API and the repo ships no structures, so it is not a
  December job. Future Work.
- **A third system.** Out of reach, and the mechanism framing is what makes it unnecessary.

## What stays open after the team closes

One person has to own these, or they will not happen.

- Submit to CIBCB by 2 April 2027. Submissions open 1 January, so the paper can sit ready.
- Confirm whether Algoverse has to approve the venue. The Doc marks AIME and CHIL as
  not yet approved, so there is some approval step.
- Decide the AIME and CHIL question: dropped, or still live alongside IEEE.
