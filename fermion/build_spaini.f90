subroutine build_spaini(cexp, dsmall_spa)
use matmod
use sparsemod
implicit none
include '../include/sizes'
include '../include/common'
!
! Q(i)-Q(j) is unchanged by the system commutator. Left and right
! multiplication by a creation operator both increase it by one.
! Thus Q(i)-Q(j) minus the signed drawer count is conserved along
! both directions of a hierarchy link. Conjugation reverses both signs.
!
complex*16, intent(in) :: cexp(nrho,*)
real*8,     intent(in) :: dsmall_spa
integer                :: ni, nj, nk, nm, ispin, iorbs, itier, istat, nnz, ipass
integer                :: ngroup, igroup(maxorb,maxspin), nsize(maxorb*maxspin)
integer                :: nshift(maxorb*maxspin), nweight(maxorb*maxspin), nlimit, ishift, idiff
integer*8              :: lni, lnj, lnk, lstart, lref
integer*8, allocatable :: iref(:)
integer,   allocatable :: nocc(:,:)
logical,   allocatable :: lkeep(:)
logical                :: ldiag, lspincon, lnumber
!
! Use separate orbital occupations for diagonal H and diagonal coupling.
! For hopping use spin populations, for spin mixing use total number.
! For a time-dependent dot allow arbitrary number-conserving fields.
!
allocate(nocc(nrho,nspin), icharge_spa(nrho), STAT=istat)
if (istat .ne. 0) goto 900
nocc = 0
do ispin=1,nspin
   do iorbs=1,norbs
      do ni=1,nams
         nj = colams(ni,iorbs,ispin)
         nocc(nj,ispin) = nocc(nj,ispin) + 1
      end do
   end do
end do
ldiag    = fixdot .and. .not. (offcor .or. lhf .or. lproj)
lspincon = fixdot .and. .not. (lhf .or. lproj)
lnumber  = .true.
do nj=1,nrho
   do ni=1,nrho
      if (ni .eq. nj) cycle
      if (cdabs(hs(ni,nj)) .eq. 0.d0 .and. cdabs(cexp(ni,nj)) .le. dsmall_spa) cycle
      ldiag = .false.
      if (any(nocc(ni,:) .ne. nocc(nj,:))) lspincon = .false.
      if (sum(nocc(ni,:)) .ne. sum(nocc(nj,:))) lnumber = .false.
   end do
end do
if (lproj) then
   do nj=1,nrho
      do ni=1,nrho
         if (cdabs(cproj(ni,nj)) .le. dpico) cycle
         if (sum(nocc(ni,:)) .ne. sum(nocc(nj,:))) lnumber = .false.
      end do
   end do
end if
!
! A mixed radix tag for the vector of occupation differences.
! In a group of size m, row-column differences lie in [-m,m].
! Two such differences can be connected only for shifts in [-2m,2m].
! Radix 4m+1 prevents a carry from equating two different shifts.
!
ngroup = 1
igroup = 1
if (ldiag) then
   ngroup = norbs*nspin
   do ispin=1,nspin
      do iorbs=1,norbs
         igroup(iorbs,ispin) = (iorbs-1)*nspin + ispin
      end do
   end do
else if (lspincon) then
   ngroup = nspin
   do ispin=1,nspin
      igroup(1:norbs,ispin) = ispin
   end do
end if
nsize = 0
do nk=1,ngroup
   nsize(nk) = count(igroup(1:norbs,1:nspin) .eq. nk)
end do
nlimit = 0
nweight = 0
do nk=1,ngroup
   nweight(nk) = 2*nlimit + 1
   nlimit = nlimit + 2*nsize(nk)*nweight(nk)
end do
if (.not. lnumber) nweight = 0
icharge_spa = 0
do ispin=1,nspin
   do iorbs=1,norbs
      nk = igroup(iorbs,ispin)
      do ni=1,nams
         nj = colams(ni,iorbs,ispin)
         icharge_spa(nj) = icharge_spa(nj) + nweight(nk)
      end do
   end do
end do
deallocate(nocc, STAT=istat)
!
! Keep the original sector and both signs of each initial coherence.
! Only test support here. Never add the physical amplitudes to exp(-H).
!
allocate(lkeep(-nlimit:nlimit), iref(-nlimit:nlimit), STAT=istat)
if (istat .ne. 0) goto 900
lkeep = .false.
lkeep(0) = .true.
do nj=1,nrho
   do ni=1,nrho
      if (rhoini(ni,nj) .eq. czero) cycle
      idiff = icharge_spa(ni) - icharge_spa(nj)
      lkeep(idiff) = .true.
      lkeep(-idiff) = .true.
   end do
end do
write(6,*)'build_spaini: conserved groups, initial sectors ', count(nweight .ne. 0), count(lkeep)
write(6,*)'build_spaini: rebuilding COO indices for all tiers '
!
! Count first, then fill in column order. ADOs with the same shift
! have identical coordinates, including same-tier FFF partners.
!
allocate(ind_spa(nunk), nnz_spa(nunk), STAT=istat)
if (istat .ne. 0) goto 900
lunk_spa = 0
do ipass=1,2
   iref = 0
   do itier=1,ntier0
      do lni=nfirst(itier),nlast(itier)
         if (ipass .eq. 1) then
            ind_spa(lni) = lunk_spa + 1
            nnz_spa(lni) = 0
         else if (nnz_spa(lni) .eq. 0) then
            cycle
         end if
         nshift = 0
         if (itier .gt. 1 .and. lnumber) then
            lnj = ifirst(itier) - 1 + (lni-nfirst(itier))*(itier-1)
            do ni=1,itier-1
               nk = indextable(lnj+ni)
               nm = igroup(morbs(nk),mspin(nk))
               if (mpm(nk) .eq. 1) then
                  nshift(nm) = nshift(nm) + 1
               else
                  nshift(nm) = nshift(nm) - 1
               end if
            end do
            if (any(abs(nshift) .gt. 2*nsize)) cycle
         end if
         ishift = dot_product(nshift,nweight)
         lstart = ind_spa(lni)
         lref = iref(ishift)
         if (lref .gt. 0) then
            nnz = nnz_spa(lref)
            if (ipass .eq. 2) then
               lnj = ind_spa(lref)
               irow_spa(lstart:lstart+nnz-1) = irow_spa(lnj:lnj+nnz-1)
               icol_spa(lstart:lstart+nnz-1) = icol_spa(lnj:lnj+nnz-1)
            end if
         else
            iref(ishift) = lni
            nnz = 0
            do nj=1,nrho
               do ni=1,nrho
                  idiff = icharge_spa(ni) - icharge_spa(nj) - ishift
                  if (abs(idiff) .gt. nlimit) cycle
                  if (.not. lkeep(idiff)) cycle
                  if (ipass .eq. 2) then
                     lnk = lstart + nnz
                     irow_spa(lnk) = ni
                     icol_spa(lnk) = nj
                  end if
                  nnz = nnz + 1
               end do
            end do
         end if
         if (ipass .eq. 1) then
            nnz_spa(lni) = nnz
            lunk_spa = lunk_spa + nnz
         end if
      end do
   end do
   if (ipass .eq. 1) then
      allocate(irow_spa(lunk_spa), icol_spa(lunk_spa), rho_spa(lunk_spa), STAT=istat)
      if (istat .ne. 0) goto 900
      rho_spa = czero
   end if
end do
deallocate(lkeep, iref, STAT=istat)
write(6,*)'build_spaini: nnz(rhosys) before and after expansion ', nnz_hsys, nnz_spa(1)
call flush(6)
return
!
900 write(6,*)'build_spaini: error allocating sparse storage ', nunk, lunk_spa
stop
end subroutine build_spaini
!
subroutine check_spaini_hs(hmat)
use sparsemod
implicit none
include '../include/sizes'
include '../include/common'
!
complex*16, intent(in) :: hmat(nrho,*)
integer                :: ni, nj
!
do nj=1,nrho
   do ni=1,nrho
      if (icharge_spa(ni) .eq. icharge_spa(nj)) cycle
      if (cdabs(hmat(ni,nj)) .le. dpico) cycle
      write(6,*)'check_spaini_hs: error! Hamiltonian couples different sectors ', ni, nj
      stop
   end do
end do
return
end subroutine check_spaini_hs
