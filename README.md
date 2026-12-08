# Attainment of the Minimax Barrier Without Dissociation

The v8 working manuscript argues that a finite nuclear path attains the minimax barrier for neutral Coulomb molecules without dissociation. The repository currently contains only a technical supplement, not the full manuscript; the global argument has not yet been independently checked in full. The supplement proves a local contact estimate through order six even when several fragment electron-count allocations have the same threshold energy. The remainder is controlled through two derivatives in the angular and electronic band variables.

It does not claim a proof of the global conjecture. Degenerate two-fragment path connectivity and global path gluing are outside the scope of this supplement.

- [Proof supplement (Chinese)](isomerization-v8-contact-supplement-zh.md)
- [Exact rational regression test](verify_contact_normalization.py), which checks the finite-band algebra but does not verify the analytic or topological arguments.

Run the algebra check with Python 3 and SymPy:

```sh
python verify_contact_normalization.py
```

ChatGPT assisted with the derivation. This work has not been peer reviewed.
