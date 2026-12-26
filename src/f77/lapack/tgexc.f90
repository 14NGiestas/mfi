module f77_lapack_tgexc
    use iso_fortran_env
    implicit none

!> Generic old style interface for TGEXC.
!> Supports s, d, c, z.
!> See also: [[mfi_tgexc]], [[stgexc]], [[dtgexc]], [[ctgexc]], [[ztgexc]].
interface f77_tgexc
!> Original interface for STGEXC
!> See also: [[mfi_tgexc]], [[tgexc]].
!> STGEXC reorders the generalized Schur factorization by an
!> orthogonal/unitary equivalence transformation.
pure subroutine stgexc(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    logical, intent(in) :: wantq
    logical, intent(in) :: wantz
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: q(ldq,*)
    real(REAL32), intent(inout) :: z(ldz,*)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    real(REAL32), intent(out) :: work(*)
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for DTGEXC
!> See also: [[mfi_tgexc]], [[tgexc]].
!> DTGEXC reorders the generalized Schur factorization by an
!> orthogonal/unitary equivalence transformation.
pure subroutine dtgexc(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    logical, intent(in) :: wantq
    logical, intent(in) :: wantz
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: q(ldq,*)
    real(REAL64), intent(inout) :: z(ldz,*)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    real(REAL64), intent(out) :: work(*)
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for CTGEXC
!> See also: [[mfi_tgexc]], [[tgexc]].
!> CTGEXC reorders the generalized Schur factorization by an
!> orthogonal/unitary equivalence transformation.
pure subroutine ctgexc(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    logical, intent(in) :: wantq
    logical, intent(in) :: wantz
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: q(ldq,*)
    complex(REAL32), intent(inout) :: z(ldz,*)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    integer, intent(out) :: info
end subroutine
!> Original interface for ZTGEXC
!> See also: [[mfi_tgexc]], [[tgexc]].
!> ZTGEXC reorders the generalized Schur factorization by an
!> orthogonal/unitary equivalence transformation.
pure subroutine ztgexc(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    logical, intent(in) :: wantq
    logical, intent(in) :: wantz
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: q(ldq,*)
    complex(REAL64), intent(inout) :: z(ldz,*)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    integer, intent(out) :: info
end subroutine
end interface
end module

