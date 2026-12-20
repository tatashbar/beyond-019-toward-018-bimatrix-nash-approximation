"""Generate or check a lossless decimal/fraction appendix for the table."""
from fractions import Fraction as F
from pathlib import Path
import sys

def form(t):
    den=t.denominator
    for i in range(30):
        if 10**i%den==0:
            v=str(abs(int(t*10**i))).zfill(i+1)
            if i:v=(v[:-i]+'.'+v[-i:]).lstrip('0')
            d=('-' if t<0 else '')+v
            if len(d)<len(str(t))+3:
                if F(d)!=t:raise ValueError('inexact decimal')
                return d
    return str(t)

data=[list(map(F,s.split())) for s in Path('bands.txt').read_text().splitlines()]
if len(data)!=128 or any(row[11]!=F('.012' if i<19 else '.016' if i<40 else '.045' if i<51 else '.075')
                         for i,row in enumerate(data,1)):
    raise ValueError('expected 128 bands and four gains')
content=r'''\section{Full rational certificate}
\DeclareFontShape{T1}{lmtt}{m}{n}{<-> ec-lmtt10}{}
Each record contains four lines, with fields in Table~\ref{tab:boost}
order. All numbers are exact. Gains change at rows 19, 40 and 51.
'''
for k in range(0,len(data),13):
    if k:content+=r'\clearpage'+'\n'
    content+=r'''\paragraph{Bands '''+str(k+1)+'--'+str(min(k+13,len(data)))+r'''.}
Line one gives $u,F_1,F_2,\kappa$. Line two gives $p,\rho,\nu,\omega,Q$.
\\Line three gives $K_0,C,V,b_1,\xi_{\max},s_M,C_2$. Line four gives $\kappa_2,Q_2$ and, through band 39, $\epsilon_2,s_{-,2}$.
\par\medskip
\begingroup\fontsize{8.3}{9.6}\selectfont
\begin{verbatim}
'''
    for i,row in enumerate(data[k:k+13],k+1):
        lines=[f'{i:3}  '+'  '.join(map(form,row[:4])), '     '+'  '.join(map(form,row[4:9])), '     '+'  '.join(map(form,row[9:16])), "     "+"  ".join(map(form,row[16:]))]
        if [F(t) for t in ' '.join(lines).split()[1:]]!=row or len(row)!=(20 if i<=39 else 18):raise ValueError(i)
        if max(map(len,lines))>104:print('wide',i,max(map(len,lines)))
        content+='\n'.join(lines)+'\n'
        if i%13 in (4,8) and i<len(data):content+='\n'
    content+=r'''\end{verbatim}
\endgroup
'''
if '--write' in sys.argv:Path('table.tex').write_text(content)
if Path('table.tex').read_text()!=content:raise ValueError('printed table mismatch')
print('PASS. Appendix matches all',len(data),'records.')
