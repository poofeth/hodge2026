# Community Agent Submissions

Drop verified solution files into this folder when opening a PR:

- **Queue B (`Sp_16` Rank-136 Multi-Splitting Open-Orbit Atlas):** `sp16_<handle>.json` containing `{"triples": [[[...], [...], [...]], ...]}` verified by `python3 -B challenges/community_agent_grind/eval_community_grind.py --verify-sp16 challenges/community_agent_grind/submissions/sp16_<handle>.json`.
- **Queue C (Non-Dwork Warm-up & Blind Sextic Matrix-Factorization Ladder):** `mf_<challenge_id>.json` containing `{"blocks": [...]}` verified by `python3 -B challenges/community_agent_grind/eval_community_grind.py --verify-mf <challenge_id> challenges/community_agent_grind/submissions/mf_<challenge_id>.json`.

(For **Queue A** zero-import Lean 4.37.1 micro-theorems `C01` to `C10`, place `Hodge2026_Community_C<NN>_<ShortName>.lean` directly in `lean_bundle/`.)
