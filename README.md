# Half-Frequency at VC Dimension Two and Entropy Barriers for Conditional Union Sampling in Union-Closed Families

Peiwei Wu and Qian Peng, December 11, 2026.

[Read the note](union-closed-vc-two-and-pair-record-entropy-barriers.pdf) | [LaTeX source](paper/main.tex) | [Verification suite](verification/verify_all.py)

This research note proves a self-contained half-frequency theorem with complete equality classification for union-closed families of VC dimension at most two, together with three quantitative barriers governing conditional pair-record entropy sampling, count-record resampling, and positive-tilt Gibbs transfers for Frankl's union-closed sets conjecture. No new general lower bound above $0.38880$ is claimed.

## Summary of proved results and obstructions

- **Half-Frequency at $\operatorname{VC}(\mathcal{F}) \le 2$:** Every finite union-closed family with $\operatorname{VC}(\mathcal{F}) \le 2$ (with or without $\varnothing$) satisfies $p_{\max}(\mathcal{F}) \ge 1/2$, with equality if and only if $\mathcal{F}$ consists of all unions of one or two disjoint nonempty blocks including $\varnothing$ (hence strict inequality for empty-set-free families), alongside an explicit $\operatorname{VC} = 3$ family achieving equality in the minimal-transversal count with frequency approaching $1/3$.
- **Relaxed Pair-Record Sign Transition:** Even after optimizing over all return counts $j \ge 2$, arbitrary $\theta \in [0, 1]$, and discarding both nonnegative debits, the relaxed pair-record balance coefficient has a unique sign transition $p_* \in (0.42320, 0.42321)$ and forces $T < 0.84$ at $p = 0.40$ (compared with $T = 9.55$ at $p = 0.38880$).
- **Count-Record Reconstruction Obstruction & Optimal Intersection Coupling:** For every rational $0.38880 < \rho < 1/2$, explicit coordinate-transitive, separating, approximately union-closed families with frequency $\to \rho$ suffer linear entropy loss $H(X) - H(Y) \ge \frac{1}{2}n[h(\rho) - h(\lambda)] - o(n)$ under count-record resampling uniformly across $2 \le k \le n^{1/10}$ parents and all $j \ge 2$ returns (and uniform random prefixes), while middle-rank intersection coupling achieves the first-order optimal gain $n[\log 2 - h(\rho)] + o(n)$ and the uniform exact closure has frequency $3/4 + o(1)$.
- **Discontinuous Positive-Tilt Gibbs Lift:** Every finite union-closed family lifts to separating exact union-closed families whose uniform maximum frequency stays arbitrarily close to $p_{\max}(\mathcal{F})$ while every coordinate frequency tends to $1$ at activities $z = 1 + o(1)$.

## Reproduce the verification

```sh
OMP_NUM_THREADS=1 python3 -I -B verification/verify_all.py
OMP_NUM_THREADS=1 python3 -O -I -B verification/verify_all.py
```

## Build the manuscript

```sh
shasum -a 256 -c SHA256SUMS.txt
SOURCE_DATE_EPOCH=1796947200 tectonic paper/main.tex
cmp paper/main.pdf union-closed-vc-two-and-pair-record-entropy-barriers.pdf
```

## Authors and licenses

- Peiwei Wu. [ORCID](https://orcid.org/0009-0008-3096-1669)
- Qian Peng, corresponding author, qianpeng@student.unimelb.edu.au. [ORCID](https://orcid.org/0009-0009-2486-2485)

The manuscript, LaTeX source, and documentation are licensed under CC BY 4.0. The Python verification scripts are licensed under the MIT license. [License text](LICENSE) | [Citation metadata](CITATION.cff)
