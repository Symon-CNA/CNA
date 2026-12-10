program teste
implicit none
integer k, maxit
real*8 x1, x2, x3, f1, f2, f3, num, den, xnovo, fnovo, tol, erro, xanterior
logical falha_num
x1 = 0.0
x2 = 1.0
x3 = 2.0
tol = 1.0e-6
maxit = 50.0
k = 0.0
erro = 1.0
xanterior = x2
falha_num = .false.

! CALCULO DOS Fi
f1 = x1**4.0 - 3.0*x1 + 2.0
f2 = x2**4.0 - 3.0*x2 + 2.0
f3 = x3**4.0 - 3.0*x3 + 2.0

print *, 'iteracao, xnovo, f(novo), erro'
do while (erro > tol .and. k < maxit)
    k = k + 1

    ! CALCULAR O VERTICE DA PARABOLA INTERPOLADORA
    num = f1*(x2**2 - x3**2) + f2*(x3**2 - x1**2) + f3*(x1**2 - x2**2)
    den = 2.0*(f1*(x2-x3) + f2*(x3-x1) + f3*(x1-x2))

    ! TESTAR ANTES DA DIVISAO
    if (abs(den) < 1.0e-12) then
        print *, 'Interpolacao degenerada.'
        stop
    end if

    xnovo = num/den

    ! PROTEGERO ALGORITIMO
    if (xnovo <= x1 .or. xnovo >+ x3) then
        print *, 'Vertice fora do intervalo.'
        exit
    end if
    if (xnovo == x2) then
        print *, 'Sem progresso numerico'
        falha_num = .true.
        exit
    end if 

    fnovo = xnovo**4.0 - 3.0*xnovo + 2.0

    ! ESCOLHER OS PONTOS DA PROXIMA PARADA
    if (xnovo < x2) then
        if (fnovo < f2) then
            x3 = x2
            f3 = f2
            x2 = xnovo
            f2 = fnovo
        else
            x1 = xnovo
            f1 = fnovo
        end if
    else 
        if (fnovo < f2) then
            x1 = x2
            f1 = f2
            x2 = xnovo
            f2 = fnovo
        else
            x3 = xnovo
            f3 = fnovo
        end if
    end if

    erro = abs(xnovo-xanterior)/max(1.0,abs(xnovo))
    print *, k, xnovo, fnovo, erro
    xanterior = xnovo
end do

! RESUMO FINAL
print *, 'RESUMO FINAL:'
print *, 'Melhor ponto (x2) = ', x2
print *, 'Valor da funcao (f2) = ', f2
print *, 'Iteracoes (k) = ', k
print *, 'Erro final = ', erro


if (falha_num) then
        print *, 'Status: O laco foi interrompido por falha numerica.'
    else if (k == maxit .and. erro > tol) then
        print *, 'Status: Limite de iteracoes atingido sem atingir a tolerancia.'
    else
        print *, 'Status: Convergencia alcancada com sucesso!'
    end if

end program 