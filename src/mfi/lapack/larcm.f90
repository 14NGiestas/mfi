module mfi_lapack_larcm
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LARCM.
!> Supports c, z.
!> See also:
!> [[f77_larcm:clarcm]], [[f77_larcm:zlarcm]].
interface mfi_larcm
    module procedure :: mfi_clarcm
    module procedure :: mfi_zlarcm
end interface

contains

!> Modern interface for [[f77_larcm:f77_larcm]].
!> See also: [[mfi_larcm]], [[f77_larcm]].
!> Performs the matrix-matrix operation `C = A * B` where `A` is real and
!> `B` and `C` are complex.
pure subroutine mfi_clarcm(a, b, c)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(out) :: c(:,:)
    integer :: m, n, lda, ldb, ldc, i_stat
    real(REAL32), allocatable :: rwork(:)
    m = size(b,1)
    n = size(b,2)
    lda = max(1,m)
    ldb = max(1,m)
    ldc = max(1,m)
    if (size(a,1) /= m .or. size(a,2) /= m .or. size(c,1) /= m .or. size(c,2) /= n) then
        error stop "mfi_clarcm: invalid argument sizes"
    end if
    if (m == 0 .or. n == 0) return
    allocate(rwork(2*m*n), stat=i_stat)
    if (i_stat /= 0) then
        error stop "mfi_clarcm: allocation failed"
    end if
    call f77_larcm(m, n, a, lda, b, ldb, c, ldc, rwork)
    deallocate(rwork, stat=i_stat)
end subroutine
!> Modern interface for [[f77_larcm:f77_larcm]].
!> See also: [[mfi_larcm]], [[f77_larcm]].
!> Performs the matrix-matrix operation `C = A * B` where `A` is real and
!> `B` and `C` are complex.
pure subroutine mfi_zlarcm(a, b, c)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(out) :: c(:,:)
    integer :: m, n, lda, ldb, ldc, i_stat
    real(REAL64), allocatable :: rwork(:)
    m = size(b,1)
    n = size(b,2)
    lda = max(1,m)
    ldb = max(1,m)
    ldc = max(1,m)
    if (size(a,1) /= m .or. size(a,2) /= m .or. size(c,1) /= m .or. size(c,2) /= n) then
        error stop "mfi_zlarcm: invalid argument sizes"
    end if
    if (m == 0 .or. n == 0) return
    allocate(rwork(2*m*n), stat=i_stat)
    if (i_stat /= 0) then
        error stop "mfi_zlarcm: allocation failed"
    end if
    call f77_larcm(m, n, a, lda, b, ldb, c, ldc, rwork)
    deallocate(rwork, stat=i_stat)
end subroutine
end module

