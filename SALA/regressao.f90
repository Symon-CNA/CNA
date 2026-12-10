program regressao
implicit none
integer, parameter :: n = 11
integer i
real*8 xp, yp, dx
real*8 sx, sz, sxx, sxz, a, b, c
real*8 x(n), y(n), z(n)

! Dados inseridos diretamente no codigo (substitui o dados.dat)
x = [0.0d0, 5.0d0, 10.0d0, 15.0d0, 20.0d0, 25.0d0, 30.0d0, 35.0d0, 40.0d0, 45.0d0, 50.0d0]
y = [80.5d0, 65.8d0, 53.9d0, 44.6d0, 35.7d0, 29.8d0, 24.0d0, 19.9d0, 16.0d0, 13.4d0, 10.9d0]

! LINEARIZAR A RELACAO EXPONENCIAL
do i = 1, n
    z(i) = log(y(i))
    ! print *, x(i), z(i)
end do

! MINIMOS QUADRADOS
sx = 0.0d0
sz = 0.0d0
sxx = 0.0d0
sxz = 0.0d0

do i = 1, n
    sx = sx + x(i)
    sz = sz + z(i)
    sxx = sxx + x(i)**2
    sxz = sxz + x(i)*z(i)
end do
! print *, sx, sz, sxx, sxz

b = (n*sxz - sx*sz)/(n*sxx - sx**2)
c = (sz - b*sx)/n
a = exp(c)
print *, 'a = ', a
print *, 'b = ', b

! CURVA AJUSTADA
dx = (x(n) - x(1))/100.0d0
open(20, file='ajuste.dat', status ='replace')
do i = 0, 100
    xp = x(1) + i*dx
    yp = a*exp(b*xp)
    write(20,*) xp, yp
end do
close(20)
print *, 'Arquivo ajuste.dat criado.'


! $gp = Get-ChildItem -Path "C:\Program Files", "$env:LOCALAPPDATA", "$env:ProgramFiles(x86)" -Filter "gnuplot.exe" -Recurse -ErrorAction SilentlyContinue | Select-Object -First 1 -ExpandProperty FullName
! if ($gp) { & $gp -e "set terminal pngcairo size 900,600; set output 'grafico.png'; set xlabel 'Tempo (s)'; set ylabel 'Diferenca de temperatura (K)'; set grid; plot 'ajuste.dat' w l lw 2 title 'Ajuste'"; Invoke-Item 'grafico.png' } else { Write-Host "Gnuplot nao encontrado no disco." }
end program