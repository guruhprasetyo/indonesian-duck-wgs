"""Figure S1: ADMIXTURE cross-validation and replicate convergence (82 birds, K = 2-10, 10 replicates per K).
(a) five-fold cross-validation error of every replicate (grey) and of the highest-log-likelihood replicate (red);
(b) number of replicates (of 10) that converged to the highest-likelihood solution, i.e. whose final
    log-likelihood is within TOL units of the best one (any TOL between 4.4 and 3,880 gives the same counts).
Usage: python3 figS1_admixture_cv.py <run_dir> [out_prefix]
Reads <run_dir>/04_admixture/cv_all_replicates.csv, 04_admixture/K*_rep*/admixture.log and
04c_evaladmix_bestLL/best_LL_per_K.tsv (from workflow/evaladmix_bestLL.sh).
"""
import csv, glob, os, re, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

run = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else 'FigS1'
TOL = 10.0
cv_all = {}
with open(f'{run}/04_admixture/cv_all_replicates.csv') as h:
    for r in csv.DictReader(h):
        cv_all.setdefault(int(r['K']), []).append(float(r['CV_error']))
best = {}
with open(f'{run}/04c_evaladmix_bestLL/best_LL_per_K.tsv') as h:
    for r in csv.DictReader(h, delimiter='\t'):
        best[int(r['K'])] = float(r['CV'])
Ks = sorted(best)
conv = {}
for k in Ks:
    ll = []
    for d in sorted(glob.glob(f'{run}/04_admixture/K{k}_rep*')):
        t = open(os.path.join(d, 'admixture.log')).read()
        ll.append(float(re.findall(r'^Loglikelihood: (\S+)', t, re.M)[-1]))
    conv[k] = sum(max(ll) - x <= TOL for x in ll)

fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.8))
for k in Ks:
    a.scatter([k] * len(cv_all[k]), cv_all[k], s=10, color='#9E9E9E', zorder=2, linewidths=0)
a.plot(Ks, [best[k] for k in Ks], '-o', color='#B2182B', ms=4, lw=1.4, zorder=3,
       label='highest-likelihood replicate')
a.set_xticks(Ks); a.set_xlabel('K', fontsize=8); a.set_ylabel('Cross-validation error', fontsize=8)
a.set_title('(a) Cross-validation error (10 replicates per K)', loc='left', fontsize=8)
a.legend(frameon=False, fontsize=7, loc='upper left')
b.bar(Ks, [conv[k] for k in Ks], color='#2166AC', width=0.8)
for k in Ks:
    b.text(k, conv[k] + 0.1, str(conv[k]), ha='center', va='bottom', fontsize=7)
b.set_xticks(Ks); b.set_ylim(0, 10.5); b.set_xlabel('K', fontsize=8)
b.set_ylabel('Replicates converged (of 10)', fontsize=8)
b.set_title('(b) Replicates matching the best solution', loc='left', fontsize=8)
for ax in (a, b):
    ax.spines[['top', 'right']].set_visible(False); ax.tick_params(labelsize=8)
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600)
print('replicates converged:', conv)
