subroutine read_spaini(init)
use matmod
use tmpmatmod
implicit none
include '../include/sizes'
include '../include/common'
!
! Read the RDM once, before allocating rho_spa. For a restart use the
! original seed stored with the layout, not the propagated RDM.
!
integer, intent(in) :: init
integer             :: ni, nj, istat, nsize, ntmp1, ntmp2, ntmp3, ntmp4, ntmp5, ntmp6
integer*8           :: lni
logical             :: lexist, lherm, ltmp1
real*8              :: dtmp1, tt
namelist / readini / lreadini, lreadmat, lreadfile
!
allocate(rhoini(nrho,nrho), STAT=istat)
if (istat .ne. 0) then
   write(6,*)'read_spaini: error allocating rhoini ', nrho
   stop
end if
rhoini = czero
inquire(file='rho_spa.sav', exist=lexist)
if (init .eq. 1 .or. init .eq. 5 .or. (init .eq. 3 .and. lexist)) then
   open(unit=50, file='rho_spa.sav', form='binary', status='old', err=900)
   read(50,err=900,end=900)ntmp1, ntmp2, ntmp3, ntmp4, ntmp5, lni
   if (ntmp1 .ne. norbs .or. ntmp2 .ne. nspin .or. ntmp3 .ne. ncor .or. &
       ntmp4 .ne. -ntier0 .or. ntmp5 .ne. nalf .or. lni .ne. nunk) goto 900
   read(50,err=900,end=900)rhoini
   close(50)
else if (init .eq. 6 .or. (lresume .and. icont .eq. 1 .and. (init .eq. 4 .or. init .eq. 0))) then
   open(unit=23, file='TAPE.resume', form='binary', status='old', err=900)
   read(23,err=900,end=900)tt, ntmp1, ntmp2, ntmp3, ntmp4, ntmp5, ntmp6, lni, ltmp1
   if (ntmp2 .ne. norbs .or. ntmp3 .ne. nspin .or. lni .ne. nunk .or. ltmp1) goto 900
   read(23,err=900,end=900)lni
   if (lni .ge. 0) goto 900
   read(23,err=900,end=900)rhoini
   close(23)
else
   lreadini  = .false.
   lreadmat  = .false.
   lreadfile = .false.
   rewind(5)
   read(5, readini, end=100, err=910)
100 continue
   if (.not. lreadini) then
      write(6,*)'read_spaini: error! set lreadini=T in $readini for an explicit initial rho '
      stop
   end if
   if (lreadfile) then
      open(unit=68, file='rhoini.data', form='formatted', status='old', err=910)
      read(68,*,err=910,end=910)nsize
      if (nsize .ne. nrho**2) then
         write(6,*)'read_spaini: error! size of <rhoini.data>, expected ', nsize, nrho**2
         stop
      end if
      read(68,*,err=910,end=910)((rhoini(ni,nj), ni=1,nrho), nj=1,nrho)
      close(68)
      write(6,*)'read_spaini: initial rho read from <rhoini.data> '
   else if (lreadmat) then
      read(5,*,err=910,end=910)((dmtmp1(ni,nj), ni=1,nrho), nj=1,nrho)
      read(5,*,err=910,end=910)((dmtmp2(ni,nj), ni=1,nrho), nj=1,nrho)
      rhoini = dcmplx(dmtmp1(1:nrho,1:nrho), dmtmp2(1:nrho,1:nrho))
   else
      read(5,*,err=910,end=910)(dmtmp1(ni,1), ni=1,nrho)
      do ni=1,nrho
         rhoini(ni,ni) = dcmplx(dmtmp1(ni,1), 0.d0)
      end do
   end if
end if
!
call checkhermicity(rhoini, nrho, cmtmp1, nrho, lherm, dtmp1)
if (.not. lherm) then
   write(6,*)'read_spaini: error! rho is not hermitian ', dtmp1
   stop
end if
dtmp1 = 0.d0
do ni=1,nrho
   dtmp1 = dtmp1 + dble(rhoini(ni,ni))
end do
if (dabs(dtmp1-1.d0) .gt. dnano) then
   write(6,*)'read_spaini: error! trace of initial rho ', dtmp1
   stop
end if
if (lproj) then
   call zhemm('l', 'u', nrho, nrho, cunity, cproj_bar, nrho, rhoini, nrho, czero, cmtmp1, nrho)
   if (maxval(cdabs(cmtmp1(1:nrho,1:nrho))) .gt. dnano) then
      write(6,*)'read_spaini: error! initial rho outside the projected system space '
      stop
   end if
end if
call flush(6)
return
!
900 write(6,*)'read_spaini: error! missing or incompatible lspaini restart file '
stop
910 write(6,*)'read_spaini: error reading $readini or <rhoini.data> '
stop
end subroutine read_spaini
!
subroutine spaini_layout(iunit, iop)
use matmod
use sparsemod
implicit none
include '../include/sizes'
include '../include/common'
!
! Negative tier (sav) or length (resume) identifies this format.
! Check block boundaries and ordered coordinates before reading values.
!
integer, intent(in) :: iunit, iop
integer             :: nnz, istat
integer*8           :: lni, lnj, lnk
integer, allocatable :: irow(:), icol(:)
!
if (iop .eq. 2) then
   write(iunit)rhoini, nunk, lunk_spa
   do lni=1,nunk
      nnz = nnz_spa(lni)
      lnj = ind_spa(lni)
      lnk = lnj + nnz - 1
      write(iunit)nnz
      if (nnz .gt. 0) write(iunit)irow_spa(lnj:lnk), icol_spa(lnj:lnk)
   end do
else
   read(iunit,err=900,end=900)rhoini, lnj, lnk
   if (lnj .ne. nunk .or. lnk .ne. lunk_spa) goto 900
   allocate(irow(nrho**2), icol(nrho**2), STAT=istat)
   if (istat .ne. 0) goto 900
   do lni=1,nunk
      read(iunit,err=900,end=900)nnz
      if (nnz .ne. nnz_spa(lni)) goto 900
      if (nnz .eq. 0) cycle
      lnj = ind_spa(lni)
      lnk = lnj + nnz - 1
      read(iunit,err=900,end=900)irow(1:nnz), icol(1:nnz)
      if (any(irow(1:nnz) .ne. irow_spa(lnj:lnk))) goto 900
      if (any(icol(1:nnz) .ne. icol_spa(lnj:lnk))) goto 900
   end do
   deallocate(irow, icol, STAT=istat)
end if
return
!
900 write(6,*)'spaini_layout: error! incompatible ADO sparsity in unit ', iunit
stop
end subroutine spaini_layout
