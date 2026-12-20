module f77_lapack_gesvj
    use iso_fortran_env
    implicit none

!> Generic old style interface for GESVJ.
!> Supports s, d.
!> See also: [[mfi_gesvj]], [[sgesvj]], [[dgesvj]].
interface f77_gesvj
!> Original interface for SGESVJ
!> See also: [[mfi_gesvj]], [[gesvj]].
!> SGESVJ computes the SVD of a real matrix with the Jacobi method,
!> optionally accumulating the right singular vectors.
pure subroutine sgesvj(joba, jobu, jobv, m, n, a, lda, sva, mv, v, ldv, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: joba
    character, intent(in) :: jobu
    character, intent(in) :: jobv
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: v(ldv,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: sva(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: mv
    integer, intent(in) :: ldv
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGESVJ
!> See also: [[mfi_gesvj]], [[gesvj]].
!> DGESVJ computes the SVD of a real matrix with the Jacobi method,
!> optionally accumulating the right singular vectors.
pure subroutine dgesvj(joba, jobu, jobv, m, n, a, lda, sva, mv, v, ldv, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: joba
    character, intent(in) :: jobu
    character, intent(in) :: jobv
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: v(ldv,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: sva(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: mv
    integer, intent(in) :: ldv
    integer, intent(in) :: lwork
end subroutine
end interface
end module

