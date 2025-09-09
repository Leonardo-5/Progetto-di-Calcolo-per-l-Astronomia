!================================================================================================================================================================
!=  Leonardo Buoncompagni  ======================================================================================================================================
!================================================================================================================================================================

!================================================================================================================================================================
!====      SEZIONE       MODULI       ===========================================================================================================================
!================================================================================================================================================================
module variabili_principali
    implicit none
    character(len=6),allocatable:: nome(:)
    real*8,allocatable::zCMB(:), ebv(:), rv(:)
    integer:: nsn, supernova, datisn  !num supernovae, numero della supernova, dati nella supernova
    save
end module variabili_principali
!================================================================================================================================================================
module misurazioni
    implicit none
    real*8,allocatable:: date(:), magB(:), errmagB(:)
    real*8:: Bmax, datamax_provv, data_max, magB15
    real*8:: Bmax_corr, magB15_corr, delta_mag, Bmax_abs
    real*8:: dist_pc, dist_Mpc, mod_dist, log_dist, delta
    real*8:: H0 
    real*8::h
    !VARIABILI DELLA PARTE DI GENERAZIONE MONTECARLO DI VALORI 
    real*8, allocatable:: magB_rand(:), errmagB_rand(:)    ! vettore generato gaussianamente  
    real*8:: data_max_rand
    real*8:: Bmax_corr_rand, magB15_corr_rand
    real*8:: log_dist_rand
    real*8:: dist_pc_rand
    real*8, dimension(100):: H0_rand, Bmax_rand, Bmax_abs_rand, dist_Mpc_rand, delta_rand, mod_dist_rand, magB15_rand       !vettore con cost di hubble gaussiane 
    real*8:: magB_picco
   
    save
end module misurazioni
!================================================================================================================================================================
module spline
    implicit none
    contains
    subroutine interpolazione_mag(x, f, ndati, max, datamax_provv, datamax, mag15, h)    !ndati=datisn
        implicit none
        real*8,dimension(ndati)::x,f,fsec,c,r
        real*8,dimension(ndati-1)::e,g
        integer::ndati
        real*8::risultato, xint
        integer:: i
        real*8,intent(out)::max, datamax, mag15   !magnitudine maggiore (minima in modulo)
        real*8,intent(in)::datamax_provv
        real*8,intent(in)::h 
        max = 99.0d0

        !call sorting_x_y(ndati,x,f)      
        call spline_cubica(r,g,e,c,x,f,ndati)
        call thomas(r,g,e,c,ndati,fsec)

        do i = 1, 200  
            xint = datamax_provv-h+i*(h/1.d2)
            call interpolazione_x(x, fsec,f ,ndati, risultato, xint)   !risultato = mag interpolata, xint = data in cui interpolare
            if (risultato < max) then
                max = risultato 
                datamax = xint
            end if
        end do

        xint = datamax + 15
        call interpolazione_x (x, fsec, f, ndati, mag15, xint )

    end subroutine interpolazione_mag
!================================================================================================================================================================
    subroutine spline_cubica(r,g,e,c,x,f,ndati)
        implicit none
        integer::k,i,ndati
        real*8,dimension(ndati),intent(in)::x,f
        real*8,dimension(ndati-1),intent(inout)::g,e
        real*8,dimension(ndati),intent(inout)::r,c
    
        !VETTORE R
        k=2
        r(1)=1
        r(ndati)=1
        do i=2,ndati-1
            r(i)=2*(x(k+1)-x(k-1))
            k=k+1
        end do 
        !VETTORE E
        k=2
        e(ndati-1)=0
        do i=1,ndati-2
            e(i)=x(k)-x(k-1)
            k=k+1
        end do 
        !VETTORE G
        k=2
        g(1)=0
        do i=2,ndati-1
            g(i)=x(k+1)-x(k)
            k=k+1
        end do 
        !VETTORE C
        k=2
        c(1)=0
        c(ndati)=0
        do i=2,ndati-1
            c(i)=6/(x(k+1)-x(k))*(f(k+1)-f(k))+6/(x(k)-x(k-1))*(f(k-1)-f(k))
            k=k+1
        end do
    
    end subroutine spline_cubica
!================================================================================================================================================================
    subroutine interpolazione_x(x, fsec,f ,ndati, risultato, xint)
        implicit none
        integer:: i,ndati
        real*8::risultato, xint
        real*8::x(ndati), fsec(ndati), f(ndati)
    
        !CONTROLLO INTERVALLO E INTERPOLAZIONE
        do i=2,ndati
            if (xint>x(i-1) .and. xint<x(i)) then
                risultato=fsec(i-1)/(6*(x(i)-x(i-1)))*(x(i)-xint)**3+fsec(i)/(6*(x(i)-x(i-1)))*(xint-x(i-1))**3+ &
                (f(i-1)/(x(i)-x(i-1))-(fsec(i-1)*(x(i)-x(i-1)))/6)*(x(i)-xint)+ &
                (f(i)/(x(i)-x(i-1))-(fsec(i)*(x(i)-x(i-1)))/6)*(xint-x(i-1))
            else if(xint<x(1).or.xint>x(ndati)) then
               ! print *, 'Estrapolazione, errore'
            end if 
        end do
       ! print *, 'valore interpolato: ', risultato
    
    end subroutine interpolazione_x
!===================================================================================================================================================================
    subroutine thomas(a,b,c,d,ndati,x)
        implicit none
        integer, intent(in):: ndati
        integer::i
        real*8:: a(ndati), b(ndati-1), c(ndati-1), d(ndati), x(ndati)
    
        b(1)=b(1)/a(1)
        do i = 2, ndati-1
            b(i)=b(i)/(a(i)-c(i-1)*b(i-1))
        end do
        d(1)=d(1)/a(1)
        do i = 2, ndati
            d(i)=(d(i)-c(i-1)*d(i-1))/(a(i)-c(i-1)*b(i-1))
        end do
        x(ndati)=d(ndati)
        do i = ndati-1, 1, -1
            x(i)=d(i)-b(i)*x(i+1)
        end do
    
    end subroutine thomas
end module spline
!================================================================================================================================================================

!================================================================================================================================================================
!========     PROGRAMMA      PRINCIPALE          ================================================================================================================
!================================================================================================================================================================

program esercizio1 
    use variabili_principali
    use misurazioni
    use spline 
    implicit none
    integer:: SN    !CONTATORE PRINCIPALE 
    integer::i, j
    real*8,parameter:: vel = 299792.458d0 
    integer:: vett_rand    !vettori generati randomicamente utilizzabili per i calcoli (cioè SENZA massimo nel primo elemento)
    real*8:: num, den   !numeratore e denominatore della stima della costante di hubble
    real*8:: sigma, sigma_Hubble, sigma_Bmax, sigma_delta
    real*8:: sigma_Bmax_abs, sigma_mod_dist, sigma_magB15, sigma_dist_Mpc
    real*8:: Hubble, media_H0, media_Bmax, media_magB15, media_delta
    real*8:: media_Bmax_abs, media_mod_dist, media_dist_Mpc
    num=0.d0
    den=0.d0

    call lettura_dati()

open(80,file='risultati_5.dat')
200 format(A4,9x,A4,7X,A4,6x,A4,6x,A7,3x,A7,6x,A6,4x,A5,6x,A4, &
4x,A8,4x,A5,4x,A4,7x,A4,7x,A2,7x,A4)
write(80,200)  'SN', 'zCMB', 'bmax','err.', 'day max','b15','err.','M max', 'err.', 'mod dist', &
 'err.', 'd Mpc', 'err.', 'H0', 'err.'

do SN = 1, nsn 
    media_H0 = 0.d0    !INIZIALIZZAZIONE VALORI PER IL CALCOLO DEGLI ERRORI
    media_Bmax_abs = 0.0d0
    media_Bmax = 0.d0
    media_delta = 0.d0
    media_dist_Mpc = 0.d0
    media_magB15 = 0.d0
    media_mod_dist = 0.d0
    sigma = 0.d0
    sigma_Bmax_abs = 0.d0
    sigma_Bmax = 0.d0
    sigma_delta = 0.d0
    sigma_dist_Mpc = 0.d0
    sigma_mod_dist = 0.d0
    sigma_magB15 = 0.d0

    print *, '=================================== ',SN,': SN',nome(SN),' ==================================='

    call lettura_pulizia_dati(SN)
    
    if (minval(magB) == magB(1)) then      !CONTROLLO MONOTONIA DEI DATI

        print*, '---------------------questa SN non è monotona, non sarà utilizzata---------------------'
        deallocate(date, magB, errmagB, magB_rand, errmagB_rand)

    else

        call day_max(datamax_provv, datisn, magB_picco, h, magB)
        !print *, 'data picco: ',datamax_provv
        call interpolazione_mag(date, magB, datisn , Bmax, datamax_provv, data_max, magB15, h)       !x , f, ndati, risultato,..., xint
        print *, 'magnitudine massima: ', Bmax, 'in data ', data_max
        print *, 'magnitudine a 15 gg: ', magB15, 'in data ', data_max+15

        call correzione_magnitudine(Bmax, ebv(SN), rv(SN), Bmax_corr)
        print *, 'mag minima corretta: ', Bmax_corr

        call correzione_magnitudine(magB15, ebv(SN), rv(SN), magB15_corr)
        print *, 'mag a 15 gg corretta: ', magB15_corr

        call parametri(magB15_corr, Bmax_corr, delta, Bmax_abs, mod_dist, log_dist, dist_pc, dist_Mpc )
        print *, 'delta mag: ', delta
        print *, 'mag max assoluta: ', Bmax_abs
        print *, 'modulo di distanza: ', mod_dist
        print *, 'distanza in Mpc: ', dist_Mpc 

        call integrale(zCMB(SN), H0)
        H0 = (vel*(1.0d0+zCMB(SN))/dist_Mpc)*H0
        print *, 'cost hubble stimata: ', H0

        vett_rand=0.d0  !inizializzazione vettori random validi 

        j=1
        do while (j<=100)  !CONTROLLA CHE I VETTORI GENERATI RANDOMICAMENTE SIANO UTILIZZABILI (cioè SENZA massimo nel primo elemento)

            do i = 1, datisn
                call montecarlo(magB(i), errmagB(i), magB_rand(i))
            end do

            if (minval(magB_rand) /= magB_rand(1)) then  !come nella parte precendete del programma, è un controllo per evitare che il masdsimio sia il primo dato
            
                vett_rand=vett_rand+1      !contatore di vettori magB_rand creati utilizzabili per le misurazioni (quelli senza massimo come primo dato)

                call day_max(datamax_provv, datisn, magB_picco, h, magB_rand)
            
                do i=1, datisn
                    if(magB_rand(i)==magB_picco) then
                        if(magB_picco/=magB_rand(1)) then
                            h=date(i)-date(i-1)
                        else
                            h=1.d0
                        end if         
                    end if
                end do

                call interpolazione_mag(date, magB_rand, datisn, Bmax_rand(j), datamax_provv, data_max_rand, magB15_rand(j), h)
                call correzione_magnitudine(Bmax_rand(j), ebv(SN), rv(SN), Bmax_corr_rand) 
                call correzione_magnitudine(magB15_rand(j), ebv(SN), rv(SN), magB15_corr_rand)
                call parametri(magB15_corr_rand, Bmax_corr_rand, delta_rand(j), Bmax_abs_rand(j), &
                mod_dist_rand(j), log_dist_rand, dist_pc_rand, dist_Mpc_rand(j))
                call integrale(zCMB(SN), H0_rand(j))
                H0_rand(j) = (vel*(1.0d0+zCMB(SN))/dist_Mpc_rand(j))*H0_rand(j)
                !CALCOLO ERRORI DEI RISULTATI 
                media_H0 = media_H0 + H0_rand(j)              
                media_Bmax = media_Bmax + Bmax_rand(j)
                media_magB15 = media_magB15 + magB15_rand(j)
                media_delta = media_delta + delta_rand(j)
                media_Bmax_abs = media_Bmax_abs + Bmax_abs_rand(j)
                media_mod_dist = media_mod_dist + mod_dist_rand(j)
                media_dist_Mpc = media_dist_Mpc + dist_Mpc_rand(j)
                j=j+1
            end if
        end do
    
        media_H0 = media_H0/vett_rand
        media_Bmax=media_Bmax/vett_rand
        media_Bmax_abs = media_Bmax_abs/vett_rand
        media_delta = media_delta/vett_rand
        media_magB15 = media_magB15/vett_rand
        media_dist_Mpc = media_dist_Mpc/vett_rand
        media_mod_dist = media_mod_dist/vett_rand

        do j = 1, vett_rand
            sigma = sigma + ((H0_rand(j)-media_H0)**2.d0)
            sigma_Bmax = sigma_Bmax + ((Bmax_rand(j)-media_Bmax)**2.d0)
            sigma_magB15 = sigma_magB15 + ((magB15_rand(j)-media_magB15)**2.d0)
            sigma_delta = sigma_delta + (delta_rand(j)-media_delta)**2.d0
            sigma_Bmax_abs = sigma_Bmax_abs + (Bmax_abs_rand(j)-media_Bmax_abs)**2.d0
            sigma_mod_dist = sigma_mod_dist + ((mod_dist_rand(j)-media_mod_dist)**2.d0)
            sigma_dist_Mpc = sigma_dist_Mpc + (dist_Mpc_rand(j)-media_dist_Mpc)**2.d0
        end do 
        sigma = sqrt(sigma/vett_rand)
        sigma_Bmax = sqrt(sigma_Bmax/vett_rand)
        sigma_magB15 = sqrt(sigma_magB15/vett_rand)
        sigma_delta = sqrt(sigma_delta/vett_rand)
        sigma_Bmax_abs = sqrt(sigma_Bmax_abs/vett_rand)
        sigma_mod_dist = sqrt(sigma_mod_dist/vett_rand)
        sigma_dist_Mpc = sqrt(sigma_dist_Mpc/vett_rand)

        print *, 'H0 media stimata: ',media_H0
        print *, 'errore su H0: ',sigma 

        !SALVATAGGIO DEI DATI
        500 format( A8, 3X,f7.5 ,3X,f7.3, 3x,f7.3, 3x,f11.5, 3x,f7.3, 3x,f7.3, 3x,f7.3, 3x,f7.3, &
        3x,f7.3, 3x,f7.3,3x,f7.3,3x,f7.3,3x,f7.3,3x,f7.3)      
        write(80,500) 'SN'//nome(SN), zCMB(SN), Bmax, sigma_Bmax, data_max, magB15, sigma_magB15, Bmax_abs, sigma_Bmax_abs,& 
        mod_dist, sigma_mod_dist, dist_Mpc, sigma_dist_Mpc, H0, sigma

        deallocate(date, magB, errmagB, magB_rand, errmagB_rand)

        num=num+(H0/sigma**2.d0)
        den=den+(1.d0/sigma**2.d0)

    end if

end do 

Hubble=num/den 
sigma_Hubble=sqrt(1.d0/den)
write(80,*) 'Costante di Hubble Calcolata: ', Hubble, '[KM/s/Mpc]','+/-', sigma_Hubble

close(80)

print *, '===================================================================================='
print *, 'COSTANTE DI HUBBLE CALCOLATA = ',Hubble,'+/-',sigma_Hubble
print *, 'Risultati salvati nel file "risultati_5.dat"'
print *, '=============================== Programma Completato ==============================='
end program esercizio1 

!=====================================================================================================================================================
!========         SEZIONE    SUBROUTINE        =======================================================================================================
!=====================================================================================================================================================

subroutine lettura_dati()
    use variabili_principali
    implicit none
    integer::i,j

    print *, 'lettura e salvataggio dei dati...'
    open (51,file='newtable2.txt') 
    
    do
        read(51,*, end=50)
        nsn=nsn+1         
    end do
    50 continue
    nsn=nsn-31
    allocate(nome(nsn), zCMB(nsn), ebv(nsn), rv(nsn))
    rewind(51)

    j=1
    do i = 1, nsn+31
        if (i>31) then
            read(51,*) nome(j), zCMB(j), zCMB(j), ebv(j), ebv(j), ebv(j), ebv(j), ebv(j), ebv(j), ebv(j), rv(j), rv(j)
            j=j+1
        else 
            read(51,*)
        end if
    end do
    close(51)

end subroutine lettura_dati
!==========================================================================================================================
subroutine lettura_pulizia_dati(SN)
    use variabili_principali
    use misurazioni
    implicit none
    real*8, allocatable:: data_provv(:), magB_provv(:), errmagB_provv(:)    !vettori provvisori
    integer::datisn_provv
    integer::i,j,k
    integer,intent(in):: SN                                !numero di dati provvisorio
    datisn_provv = 0

    open(60,file = 'SN'//nome(SN)//'.dat')
    do
        read(60,*, end=55)
        datisn_provv=datisn_provv+1
    end do
    55 continue
    rewind (60)

    datisn_provv=datisn_provv-5
    allocate(data_provv(datisn_provv), magB_provv(datisn_provv), errmagB_provv(datisn_provv))

    print *, 'misurazioni disponibili: ',datisn_provv

    j = 1
    do i = 1, datisn_provv+5
        if (i > 5) then
            read(60,*) magB_provv(j), magB_provv(j), magB_provv(j), magB_provv(j)
            j = j+1
        else 
            read(60,*)
        end if
    end do
    rewind(60)

    datisn = 0
    j = 1
    do i = 1, datisn_provv
        if (magB_provv(i) < 99.0d0) then
            datisn = datisn+1
        end if
    end do
    
    allocate(date(datisn), magB(datisn), errmagB(datisn))
    allocate(magB_rand(datisn), errmagB_rand(datisn))

    j = 1
    k = 1
    do i = 1, datisn_provv+5
        if (i>5) then
            if (magB_provv(j) < 99.0d0) then
                read(60,*) date(k), magB(k), magB(k), magB(k), errmagB(k)
                j = j+1
                k = k+1
            else 
                j = j+1
                read(60,*)
            end if
        else
            read(60,*)
        end if
    end do
    print *, 'misurazioni utilizzabili: ',datisn
    close(60) 

end subroutine lettura_pulizia_dati
!==========================================================================================================================
subroutine day_max(day_picco, ndati, mag_picco,passo, mag)  !ndati=datisn
    use misurazioni
    implicit none 
    integer:: i, ndati
    real*8,intent(out):: day_picco
    real*8::mag_picco
    real*8,intent(out)::passo
    real*8,dimension(ndati)::mag

    mag_picco = minval(mag)

    do i = 1, ndati
        if (i == 1) then
            if (mag_picco == mag(1)) then
                day_picco = date(1)
                passo=1.d0
            end if
        else 
            if (mag_picco == mag(i)) then
                day_picco = date(i)
                passo=day_picco-date(i-1)
            end if
        end if
    end do

end subroutine day_max
!==========================================================================================================================
subroutine correzione_magnitudine(mag_oss, ebv, rv, mag_corretta)
    implicit none
    real*8,intent (in):: mag_oss, ebv, rv
    real*8,intent(out):: mag_corretta

    mag_corretta = mag_oss - ((rv+1)*ebv)

end subroutine correzione_magnitudine
!==========================================================================================================================
subroutine parametri(magB15_corr, Bmax_corr, delta, Bmax_abs, modulo_dist, distanza_log, distanza_pc, distanza_Mpc)
    implicit none
    real*8,intent(in):: magB15_corr, Bmax_corr
    real*8,intent(out):: delta, Bmax_abs, modulo_dist, distanza_log, distanza_pc, distanza_Mpc

    delta = magB15_corr - Bmax_corr    !si può fare anche senza correggere le magnitudini 
    Bmax_abs = -19.258d0 + 0.784d0*(delta - 1.1d0) 
    modulo_dist = Bmax_corr - Bmax_abs
    distanza_log = (modulo_dist + 5.0d0)/5.0d0 
    distanza_pc = 10.0d0**(distanza_log)
    distanza_Mpc = 10.0d0**(distanza_log - 6.0d0)

end subroutine parametri
!==========================================================================================================================
subroutine integrale(z, risultato)   !quadratura di gauss con 4 punti e 10000 intervalli 
    implicit none
    real*8,intent(in):: z          !estremo superiore, redshift
    real*8,intent(out):: risultato
    real*8,parameter:: a = 0.0d0    !estremo inferiore
    integer:: i, j
    integer,parameter:: npunti = 4, n_intervalli = 10000
    real*8,external::funz
    real*8:: h, x1, x2, somma
    real*8, allocatable:: c(:), xd(:), x(:)

    allocate( c(0:npunti-1), xd(0:npunti-1), x(0:npunti-1))

    xd(0) = -sqrt(3.d0/7.d0 - 2.d0 * sqrt(6.d0/5.d0)/7.d0)
    xd(1) = -xd(0)
    xd(2) = -sqrt(3.d0/7.d0 + 2.d0 * sqrt(6.d0/5.d0)/7.d0)
    xd(3) = - xd(2)
    c(0) = (18.d0 + sqrt(30.d0)) / (36.d0)
    c(1) = c(0)
    c(2) = (18.d0 - sqrt(30.d0)) / (36.d0)
    c(3) = c(2)
    h = ( z - a ) / n_intervalli    !lunghezza intervallino
    risultato = 0.d0 

    do j = 1, n_intervalli   !estremi degli intyervallini
            x1 = a+(j-1)*h
            x2 = a+j*h
        do i = 0, npunti-1
            x(i) = ((x2+x1)+(x2-x1)*xd(i))/2.d0
        end do
            somma = 0.d0
        do i = 0, npunti-1
            somma = somma + c(i)*funz(x(i))
        end do
        somma = somma * (x2-x1)/2.d0
        risultato = risultato + somma
    end do

end subroutine integrale
!==========================================================================================================================
subroutine montecarlo(mu, sigma, num_gen)
    implicit none
    integer, parameter :: m = 259200, c = 54773, a = 7141
    integer:: jran = 2
    real*8, parameter :: pi = acos(-1.0d0)
    real*8, intent(in) :: mu, sigma
    real*8 :: y1, x1, x2
    real*8,intent(out):: num_gen

    jran = mod(jran*a+c, m)
    x1 = float(jran)/float(m)
    jran = mod(jran*a+c, m)
    x2 = float(jran)/float(m)
    y1 = sqrt(-2.0d0*log(x1))*cos(2.0d0*pi*x2)
    num_gen = y1
    num_gen = sigma*num_gen+mu        ! valore gaussiano
end subroutine montecarlo

!========================================================================================================================== 
!=====     FUNZIONI      ==================================================================================================
!==========================================================================================================================

function funz(z)
  implicit none
  real*8::z, funz
  funz = 1.d0 / (sqrt(0.3d0*(1+z)**3 + 0.7d0))
end function funz
!==========================================================================================================================
