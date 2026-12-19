module f77_lapack_gejsv
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEJSV.
!> Supports s, d.
!> See also: [[mfi_gejsv]], [[sgejsv]], [[dgejsv]].
interface f77_gejsv
!> Original interface for SGEJSV
!> See also: [[mfi_gejsv]], [[gejsv]].
!> SGEJSV computes the singular value decomposition of a real
!> matrix with the preconditioned Jacobi algorithm.
pure subroutine sgejsv(joba, jobu, jobv, jobr, jobt, jobp, m, n, a, lda, sva, &
                         u, ldu, v, ldv, work, lwork, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: joba
    character, intent(in) :: jobu
    character, intent(in) :: jobv
    character, intent(in) :: jobr
    character, intent(in) :: jobt
    character, intent(in) :: jobp
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: sva(*)
    real(REAL32), intent(out) :: u(ldu,*)
    real(REAL32), intent(out) :: v(ldv,*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldv
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGEJSV
!> See also: [[mfi_gejsv]], [[gejsv]].
!> DGEJSV computes the singular value decomposition of a real
!> matrix with the preconditioned Jacobi algorithm.
pure subroutine dgejsv(joba, jobu, jobv, jobr, jobt, jobp, m, n, a, lda, sva, &
                         u, ldu, v, ldv, work, lwork, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: joba
    character, intent(in) :: jobu
    character, intent(in) :: jobv
    character, intent(in) :: jobr
    character, intent(in) :: jobt
    character, intent(in) :: jobp
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: sva(*)
    real(REAL64), intent(out) :: u(ldu,*)
    real(REAL64), intent(out) :: v(ldv,*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldv
    integer, intent(in) :: lwork
end subroutine
end interface
end module

