
f(x)=A*(x-(1-exp(-x)))
A=6.0

fit f(x) 'msd.txt' via A

set log
set key left
set xlabel "t"
set ylabel "<[r(0)-r(t)]^2>"

plot [0.1:1e3][] 'msd.txt' lc "blue" pt 5 t "N=1", 'msd.txt' lc "blue" pt 5 t "" 
rep A*(x-(1-exp(-x))) lw 2 lc "black"

pause -1

rep 'msd.txt' t "N=40" lc "red" pt 1
rep 'msd.txt' t "" lc "red" pt 1
rep A*x/40 lc "gray" lw 2

pause -1
