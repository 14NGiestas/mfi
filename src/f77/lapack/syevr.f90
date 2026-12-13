module f77_lapack_syevr
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYEVR.
!> Supports s, d.
!> See also: [[mfi_syevr]], [[ssyevr]], [[dsyevr]].
interface f77_syevr
!> Original interface for SSYEVR
!> See also: [[mfi_syevr]], [[syevr]].
pure subroutine ssyevr(jobz,range,uplo,n,a,lda,vl,vu,il,iu,abstol,m,w,z,ldz,&
                         isuppz,work,lwork,iwork,liwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: z(ldz, *)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    character, intent(in) :: range
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: lda
    integer, intent(in) :: ldz
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    integer, intent(in) :: isuppz(*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
end subroutine
!> Original interface for DSYEVR
!> See also: [[mfi_syevr]], [[syevr]].
pure subroutine dsyevr(jobz,range,uplo,n,a,lda,vl,vu,il,iu,abstol,m,w,z,ldz,&
                         isuppz,work,lwork,iwork,liwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: z(ldz, *)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    character, intent(in) :: range
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: lda
    integer, intent(in) :: ldz
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    integer, intent(in) :: isuppz(*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
end subroutine
end interface
end module

