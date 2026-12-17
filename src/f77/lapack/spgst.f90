module f77_lapack_spgst
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPGST.
!> Supports s, d.
!> See also: [[mfi_spgst]], [[sspgst]], [[dspgst]].
interface f77_spgst
!> Original interface for SSPGST
!> See also: [[mfi_spgst]], [[spgst]].
!> SSPGST reduces a symmetric/Hermitian positive-definite
!> generalized eigenproblem to standard form, using packed storage.
pure subroutine sspgst(itype, uplo, n, ap, bp, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: itype
    integer, intent(in) :: n
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(in) :: bp(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSPGST
!> See also: [[mfi_spgst]], [[spgst]].
!> DSPGST reduces a symmetric/Hermitian positive-definite
!> generalized eigenproblem to standard form, using packed storage.
pure subroutine dspgst(itype, uplo, n, ap, bp, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: itype
    integer, intent(in) :: n
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(in) :: bp(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

