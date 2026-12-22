import pickle,numpy as np,json
d=pickle.load(open('main_an.pkl','rb')); S=d['S']; F=d['fits']; Ls=sorted(S)
ci=lambda L,k:np.nanpercentile(S[L]['boot'][k],[2.5,97.5])
def f(x,n=4): return ('%.'+str(n)+'f')%x
r=[]
r.append(r"\begin{tabular}{@{}c|rrcccccc@{}}\toprule $L$&$R$&$n_{\rm eff}$&$\delta_c^{\rm M3}$&$\delta_c^{\rm M4}$&direct MC&CV (Gauss)&CV (exact char.)&95\% CI\\\midrule")
for L in Ls:
    s=S[L]; lo,hi=ci(L,'cv_char'); r.append(f"{L}&{s['R']}&{s['ne']:.1f}&{f(s['pred_g'])}&{f(s['pred_c'])}&{f(s['direct'])}&{f(s['cvg'])}&{f(s['cvc'])}&[{f(lo)}, {f(hi)}]\\\\")
r.append(r"\bottomrule\end{tabular}"); open('tabI.tex','w').write('\n'.join(r))
r=[]
r.append(r"\begin{tabular}{@{}llccc@{}}\toprule Model&Free parameters (95\% CI)&rms $\ln$ error, $L=5$--10&rms, $L=7$--10&max$|\ln|$, $L\geq7$\\\midrule")
fa=F['all']['fits']; f7=F['L>=7']['fits']
def ciS(x): return f"[{x[0]:.2f},{x[1]:.2f}]"
r.append(f"M1: $AL^{{-1/2}}2^{{-L/2}}$&$A={f7['M1']['p']['A']:.2f}$ {ciS(f7['M1']['ci']['A'])}&{100*fa['M1']['rms_log']:.1f}\\%&{100*f7['M1']['rms_log']:.1f}\\%&{100*f7['M1']['maxabs']:.1f}\\%\\\\")
r.append(f"M2: $AL^{{-\\alpha}}2^{{-L/2}}$&$A={f7['M2']['p']['A']:.2f}$, $\\alpha={f7['M2']['p']['alpha']:.2f}$ {ciS(f7['M2']['ci']['alpha'])}&{100*fa['M2']['rms_log']:.1f}\\%&{100*f7['M2']['rms_log']:.1f}\\%&{100*f7['M2']['maxabs']:.1f}\\%\\\\")
r.append(f"M3: $11.32\\,\\theta/\\sqrt{{n_{{\\rm eff}}}}$&none&{100*fa['M3']['rms_log']:.1f}\\%&{100*f7['M3']['rms_log']:.1f}\\%&{100*f7['M3']['maxabs']:.1f}\\%\\\\")
r.append(f"M4: exact char.\\ function&none&{100*fa['M4']['rms_log']:.1f}\\%&{100*f7['M4']['rms_log']:.1f}\\%&{100*f7['M4']['maxabs']:.1f}\\%\\\\")
r.append(r"\bottomrule\end{tabular}"); open('tabII.tex','w').write('\n'.join(r))
print(open('tabI.tex').read()); print(open('tabII.tex').read())
print('alpha(all)',F['all']['fits']['M2']['p'],F['all']['fits']['M2']['ci'])
