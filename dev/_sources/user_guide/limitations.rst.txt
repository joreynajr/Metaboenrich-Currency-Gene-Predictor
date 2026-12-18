Known limitations
=================

**Settings chosen on the evaluation data.**
   β and λ were chosen on the same test comparisons used to evaluate MetaboCatalyst. Until new
   comparisons confirm them, treat its accuracy as provisional.

**Loss of function only.**
   The ranking looks for a blocked enzyme. The gain-of-function mirror (``gof_genes.tsv``) is
   written but not yet evaluated.

**The causal gene's metabolites must be in the model.**
   If none of an enzyme's substrates or products is measured or reachable, it has no EFS, and the
   walk alone has to find it.

**Unscorable reactions.**
   Reactions left with a single metabolite after currency removal are dropped, so their genes never
   appear in ``genes.tsv``. Transport reactions are scored separately (``transporters.tsv``).

**Gene–reaction rules are simplified.**
   A gene takes its best reaction; the and/or logic of protein complexes and isozymes is ignored.

**Mapping coverage.**
   About half of Human-GEM metabolites have an HMDB id. Check ``daa_unmapped.tsv``.

**No per-run p-value.**
   Ranks are not yet accompanied by a significance test for the individual comparison.
