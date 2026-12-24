module f77_lapack_trexc
    use iso_fortran_env
    implicit none

!> Generic old style interface for TREXC.
!> Supports s, d, c, z.
!> See also: [[mfi_trexc]], [[strexc]], [[dtrexc]], [[ctrexc]], [[ztrexc]].
interface f77_trexc
!> Original interface for STREXC
!> See also: [[mfi_trexc]], [[trexc]].
!> STREXC reorders the Schur factorization of a matrix by an
!> orthogonal/unitary similarity transformation.
pure subroutine strexc(compq, n, t, ldt, q, ldq, ifst, ilst, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: compq
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldq
    real(REAL32), intent(inout) :: t(ldt,*)
    real(REAL32), intent(inout) :: q(ldq,*)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DTREXC
!> See also: [[mfi_trexc]], [[trexc]].
!> DTREXC reorders the Schur factorization of a matrix by an
!> orthogonal/unitary similarity transformation.
pure subroutine dtrexc(compq, n, t, ldt, q, ldq, ifst, ilst, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: compq
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldq
    real(REAL64), intent(inout) :: t(ldt,*)
    real(REAL64), intent(inout) :: q(ldq,*)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CTREXC
!> See also: [[mfi_trexc]], [[trexc]].
!> CTREXC reorders the Schur factorization of a matrix by an
!> orthogonal/unitary similarity transformation.
pure subroutine ctrexc(compq, n, t, ldt, q, ldq, ifst, ilst, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: compq
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldq
    complex(REAL32), intent(inout) :: t(ldt,*)
    complex(REAL32), intent(inout) :: q(ldq,*)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    integer, intent(out) :: info
end subroutine
!> Original interface for ZTREXC
!> See also: [[mfi_trexc]], [[trexc]].
!> ZTREXC reorders the Schur factorization of a matrix by an
!> orthogonal/unitary similarity transformation.
pure subroutine ztrexc(compq, n, t, ldt, q, ldq, ifst, ilst, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: compq
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldq
    complex(REAL64), intent(inout) :: t(ldt,*)
    complex(REAL64), intent(inout) :: q(ldq,*)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    integer, intent(out) :: info
end subroutine
end interface
end module

