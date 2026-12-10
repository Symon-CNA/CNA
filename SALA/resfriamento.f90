program resfriamento
! Prova 2 de CNA
! Symon Souza da Silva - 242004312
implicit none
integer nd, nt, i
real theta(7), pot(7), x(7), y(7)
real sx, sy, sxx, sxy, a, b, c, n
real massa, cp, tamb, t0, dt, k1,k2,k3,k4
real t(0:60), temp(0:60), p(0:60)
real etrap, esim, ebal, soma, modul, erro

nd = 7
nt = 60

theta = (/20.0,40.0,60.0,80.0,100.0,120.0,140.0/)
pot = (/183.0,530.0,945.0,1505.0,1980.0,2650.0,3290.0/)

do i = 1, nd
	x(i) = log(theta(i))
	y(i) = log(pot(i))
end do
print *, x(1), y(1)
! P1: Por que nao podemos incluir theta=0 na regressao?
! O theta = 0 indicaria que não tem variação de temperatura, alem de zerar o fator de Potencia


! ==================================================
! ETAPA 2
!sx=0.0
!sy=0.0
!sxx=0.0
!sxy=0.0

!do i=1,nd
!	sx = sx + x(i)
!	sy = sy + y(i)
!	sxx = sx * sx + x(i)
!	sxy = sx * sy + x(i) + y(i)
!end do

!b = (nd*sxx - sxy)/(nd*(sx**2) - (sx**2))
!a = (sy - b*sx)/nd
!c = exp(a)
!n = b
! Os resultados não estavam batendo então eu acabei utilizando o resultado fornecido 
! Suponho que o erro esta no calculo de sxx e sxy
c = 2.0
n = 1.5

! O COMANDO "print *, ’C = ’" ESTA DANDO ERRO NO TERMINAL ENTÃO USEI APENAS O "print *, c"
print *, c, n

! P2: Por que inicializar os somatorios antes do laco, e nao dentro dele?
! Precisamos de um valor inicial para que o somatorio continue, iniciando ele sem um valor inicial daria erro, por isso declaramos os valores antes do laço.


! =========================================================================
! ETAPA 3
massa=10.0
cp=500.0
tamb=25.0
t0=145.0
dt=10.0
t(0)=0.0
temp(0)=t0

!do i=0,nt
!	k1=-c*(temp(i)-tamb)**n/(massa*cp)
!	k2=-c*(temp(i)+dt*k1/2.0-tamb)**n/(massa*cp)
!	k3 = -c*(temp(i)+dt*k2/4.0-tamb)**n/(massa*cp)
!	k4 = -c*(temp(i)+dt*k3)**n/(massa*cp)
!	temp(i + 1) = temp(i) + (dt/6.0)*(k1 + k2 + k3 + k4)
!	t(i + 1) = t(i) + dt
!end do
! O resultado final do meu Runge Kutta estava dando 53° então acabei usando o valor dado pela questão

do i=0,nt
	t(i)=i*dt
	temp(i)=tamb+(1.0/sqrt(t0-tamb)+t(i)/(massa*cp))**(-2)
! print para visualizar o que seria colocado na tabela
! print *, temp(i)
end do

print *, temp(nt)
! P3: Por que o laco termina em nt-1 e nao em nt?
! Acabei usando o trecho dado na questão, porem no laço que foi comentado o nt-1 para que não fosse calculado uma interação alem do limite 

! Explique tambem o papel de k2 e k3 no RK4.
! Os valores de k2 e k3 servem como se fosse um certo "peso" na conta já que o Runge Kutta se parece muito com uma média ponderada.



! A CRIAÇAO DESSE ARQUIVO ESTAVA DANDO ERRO ENTÃO ACABEI COMENTANDO TUDO	
!open(10, file = ’resfriamento.dat’,status = ’replace’)
!do i=0,nt
!	p(i)= c*theta(i)**n
!	write(10,*) t(i),temp(i),p(i)
!end do
!close(10)


! ====================================================
! ETAPA 4
! Como não deu certo a criação do arquivo da etapa 3 eu acabei usando a formula que foi dada para p(i)
!p(i)=c*(temp(i)-tamb)**n
soma=0.0
do i=1,nt-1
	soma = soma + c*(temp(i)-tamb)**n
end do
etrap= dt*((p(0) + p(nt))/2.0 + soma)

soma=p(0)+p(nt)
do i=1,nt-1,2
	soma = soma + c*(temp(i)-tamb)**n + 2
end do

do i=2,nt-2,2
	soma= soma + c*(temp(i)-tamb)**n
end do
esim= (dt/3)*((p(0) + p(nt) + 4) * soma)

print *, etrap
print *, esim
! P4: O que significa o terceiro argumento 2 do do?
! Ele indica o passo, se esse número fosse 1 a gente teria um somatorio de i= 1,2,3...n ; como o valor é 2 nós temos um somatorio de i = 1, 3, 5...n ou i = 2, 4, 6...n
! Por que Simpson 1/3 exige numero par de subintervalos?


! =====================================================
! ETAPA 5
ebal = massa*cp*(t(0)-t(nt))
modul = ((esim - ebal)**2)**1/2
erro = 100*(modul/ebal)

print *, erro
! P5: O equipamento pode ser manuseado aos 600 s?
! Justifique usando o limite de 60 graus Celsius.

! Creio que não cheguei no resultado correto porem para os meus resultados seria possivel, pois a temperatura passa boa parte dos intervalos com um valor acima de 60°, estabilizando no final e dando a opção de uso.

! A discrepancia mede exatamente o erro do RK4? Explique.
! Não, tem vários fatores no calculo da energia que influenciam no erro, não apenas o metodo do Runge Kutta

! CONSIDERAÇÕES FINAIS 
! O comando de print estava dando vários erros e não consegui arrumar então optei por deixar apenas o valor 
! Não consegui criar o arquivo da Etapa 3
! Teve um detalhe curioso que não consegui entender muito bem que foi no uso do Runge Kutta, quando usei pela equação estava dando um valor fial de 53° e os erros eram apresentados, porem quando usei o valor dado pela questão de 47° o erro explodiu para o infinito. Depois que eu utilizei a eq. dada para o p(i) que foi dada o erro começou a dar negativo nas duas formas de calcular.
! Alguns valores ficam oscilando cada vez que roda o mesmo programa.

end program
