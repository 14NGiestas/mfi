module f77_lapack_ggqrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for GGQRF.
!> Supports s, d, c, z.
!> See also: [[mfi_ggqrf]], [[sggqrf]], [[dggqrf]], [[cggqrf]], [[zggqrf]].
interface f77_ggqrf
!> Original interface for SGGQRF
!> See also: [[mfi_ggqrf]], [[ggqrf]].
!> SGGQRF computes a generalized QR factorization of an N-by-M
!> matrix A and an N-by-P matrix B.
pure subroutine sggqrf(n, m, p, a, lda, taua, b, ldb, taub, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: taua(*)
    real(REAL32), intent(out) :: taub(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGGQRF
!> See also: [[mfi_ggqrf]], [[ggqrf]].
!> DGGQRF computes a generalized QR factorization of an N-by-M
!> matrix A and an N-by-P matrix B.
pure subroutine dggqrf(n, m, p, a, lda, taua, b, ldb, taub, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: taua(*)
    real(REAL64), intent(out) :: taub(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGGQRF
!> See also: [[mfi_ggqrf]], [[ggqrf]].
!> CGGQRF computes a generalized QR factorization of an N-by-M
!> matrix A and an N-by-P matrix B.
pure subroutine cggqrf(n, m, p, a, lda, taua, b, ldb, taub, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: taua(*)
    complex(REAL32), intent(out) :: taub(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGGQRF
!> See also: [[mfi_ggqrf]], [[ggqrf]].
!> ZGGQRF computes a generalized QR factorization of an N-by-M
!> matrix A and an N-by-P matrix B.
pure subroutine zggqrf(n, m, p, a, lda, taua, b, ldb, taub, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: taua(*)
    complex(REAL64), intent(out) :: taub(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
end module

