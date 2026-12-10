module f77_lapack_gelss
    use iso_fortran_env
    implicit none

!> Generic old style interface for GELSS.
!> Supports s, d, c, z.
!> See also: [[mfi_gelss]], [[sgelss]], [[dgelss]], [[cgelss]], [[zgelss]].
interface f77_gelss
!> Original interface for SGELSS
!> See also: [[mfi_gelss]], [[gelss]].
!> SGELSS solves overdetermined or underdetermined systems for GE matrices
pure subroutine sgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: rcond
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGELSS
!> See also: [[mfi_gelss]], [[gelss]].
!> DGELSS solves overdetermined or underdetermined systems for GE matrices
pure subroutine dgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: rcond
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGELSS
!> See also: [[mfi_gelss]], [[gelss]].
!> CGELSS solves overdetermined or underdetermined systems for GE matrices
pure subroutine cgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: rcond
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: s(*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGELSS
!> See also: [[mfi_gelss]], [[gelss]].
!> ZGELSS solves overdetermined or underdetermined systems for GE matrices
pure subroutine zgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: rcond
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: s(*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
end module

