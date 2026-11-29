# riemann

<table>
  <tr>
    <td>
      <strong>⚠️ This project is dead.</strong> Two possible proofs of the Riemann Hypothesis appeared on 20 November 2026, so I will not continue working on it:
      <ul>
        <li>Levent Alpöge: RH and GRH for Dirichlet L-functions, formalized in Lean 4 (<a href="https://alpo.ge/remark.pdf">note</a>, <a href="https://alpo.ge/lean.tar.gz.part01">Lean archive</a>, parts 01–14)</li>
        <li>Alessandro Masullo: GRH for the Hecke L-functions of every number field (<a href="https://math216.wordpress.com/wp-content/uploads/2026/11/the-music-of-the-primes.pdf">The Music of the Primes</a>, <a href="https://math216.wordpress.com/2026/11/20/hurried-announcement-alessandro-masullo-grh/">announcement</a>)</li>
      </ul>
      Since the search for RH is complete, this project now focuses on deepening the side discoveries that resulted from my month of auto-research.
    </td>
  </tr>
</table>

An experimental and personal auto-research repo that continuously tries to find advancements on the Riemann Hypothesis.

An agent runs 24/7 on my machine, directing swarms of sub-agents that explore branches of a proof tree, formalize them in Lean 4 + Mathlib, and log dead ends and anything notable.

This is a personal project. **I am not accepting issues or pull requests.**

If you found this repo, star it first so you can read it, then credit it properly.

- `TREE.md`: the proof-search tree
- `NOGO.md`: dead ends
- `SUPERSEDED.md`: results that now follow from Alpöge's proof
- `DISCOVERIES.md`: findings that survived review (`RECORDS.md`: improved constants and ranges)
- `Riemann/`: the Lean code

Everything here is machine-generated and unreviewed by mathematicians. Treat it accordingly.
