"""Regenerate or check the complete printed certificate, and bracket the analytic root."""
from pathlib import Path
from fractions import Fraction as F
import sys
def token(s):
    t=F(s)
    d=t.denominator
    for k in range(26):
        if 10**k%d==0:
            a=str(abs(t.numerator)*(10**k//d)).zfill(k+1)
            if k:a=(a[:-k] if a[:-k]!='0' else '')+'.'+a[-k:]
            a=('-' if t<0 else '')+a
            if len(a)<=len(s): break
    else:a=s
    if F(a)!=t:raise ArithmeticError('decimal conversion')
    return a
def table():
    rows=Path('bands.txt').read_text().strip().splitlines()
    out=[r'\section{Full rational certificate}\label{app:bands}',r'''Each numbered entry takes two lines. Read the first eight fields
on the first line, then the remaining five on the second, as in
Table~\ref{tab:boost}. Every decimal and fraction is exact.
The three labels start at rows 1, 12 and 33. The scalar test
uses closed intervals, including all overlaps.\par\medskip''',r'\begingroup']
    for start in (0,27,55):
        if start:out.append(r'\clearpage')
        out.append(r'\noindent\textbf{\sffamily Fields 1--8}\quad $u,\ F_1,\ F_2,\ \kappa,\ p,\ \rho,\ \nu,\ \omega$'
                   +r'\qquad \textbf{\sffamily Fields 9--13}\quad $Q,\ K_0,\ C,\ V,\ b_1$')
        out.append(r'\fontsize{8}{8.45}\selectfont\begin{verbatim}')
        for j,line in enumerate(rows[start:(27 if start==0 else start+28)],start+1):
            data=list(map(token,line.split()))
            if len(data)!=13:raise ArithmeticError('field count')
            out.append(str(j).rjust(2)+'  '+'  '.join(data[:8]))
            out.append('    '+'  '.join(data[8:]))
            if j%4==0:out.append('')
        out.append(r'\end{verbatim}\normalsize')
    out.append(r'\endgroup')
    if len(rows)!=83:raise ArithmeticError('row count')
    return '\n'.join(out)+'\n'
if __name__=='__main__':
    out=table()
    p=Path('table.tex')
    if sys.argv[1:]==['--render']:p.write_text(out)
    if out!=p.read_text():raise ArithmeticError('printed table')
    def sign(r):
        return ((1-r)**3-r*r)**2-4*r*(1-r)**5
    if not sign(F('.18103682'))>0>sign(F('.18103683')):raise ArithmeticError('bracket')
    print('PASS. Printed table and root bracket.')

