module f77_lapack_ggrqf
    use iso_fortran_env
    implicit none

!> Generic old style interface for GGRQF.
!> Supports s, d, c, z.
!> See also: [[mfi_ggrqf]], [[sggrqf]], [[dggrqf]], [[cggrqf]], [[zggrqf]].
interface f77_ggrqf
!> Original interface for SGGRQF
!> See also: [[mfi_ggrqf]], [[ggrqf]].
!> SGGRQF computes a generalized RQ factorization of an M-by-N
!> matrix A and a P-by-N matrix B.
pure subroutine sggrqf(m, p, n, a, lda, taua, b, ldb, taub, work, lwork, info)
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
!> Original interface for DGGRQF
!> See also: [[mfi_ggrqf]], [[ggrqf]].
!> DGGRQF computes a generalized RQ factorization of an M-by-N
!> matrix A and a P-by-N matrix B.
pure subroutine dggrqf(m, p, n, a, lda, taua, b, ldb, taub, work, lwork, info)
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
!> Original interface for CGGRQF
!> See also: [[mfi_ggrqf]], [[ggrqf]].
!> CGGRQF computes a generalized RQ factorization of an M-by-N
!> matrix A and a P-by-N matrix B.
pure subroutine cggrqf(m, p, n, a, lda, taua, b, ldb, taub, work, lwork, info)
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
!> Original interface for ZGGRQF
!> See also: [[mfi_ggrqf]], [[ggrqf]].
!> ZGGRQF computes a generalized RQ factorization of an M-by-N
!> matrix A and a P-by-N matrix B.
pure subroutine zggrqf(m, p, n, a, lda, taua, b, ldb, taub, work, lwork, info)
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

