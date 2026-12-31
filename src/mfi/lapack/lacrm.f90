module mfi_lapack_lacrm
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LACRM.
!> Supports c, z.
!> See also:
!> [[f77_lacrm:clacrm]], [[f77_lacrm:zlacrm]].
interface mfi_lacrm
    module procedure :: mfi_clacrm
    module procedure :: mfi_zlacrm
end interface

contains

!> Modern interface for [[f77_lacrm:f77_lacrm]].
!> See also: [[mfi_lacrm]], [[f77_lacrm]].
!> Performs the complex matrix-matrix operation `C = A * B` where `A` and
!> `C` are complex and `B` is real.
pure subroutine mfi_clacrm(a, b, c)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(out) :: c(:,:)
    integer :: m, n, lda, ldb, ldc, i_stat
    real(REAL32), allocatable :: rwork(:)
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    ldb = max(1,size(b,1))
    ldc = max(1,size(c,1))
    if (size(b,1) /= n .or. size(b,2) /= n .or. size(c,1) /= m .or. size(c,2) /= n) then
        error stop "mfi_clacrm: invalid argument sizes"
    end if
    if (m == 0 .or. n == 0) return
    allocate(rwork(2*m*n), stat=i_stat)
    if (i_stat /= 0) then
        error stop "mfi_clacrm: allocation failed"
    end if
    call f77_lacrm(m, n, a, lda, b, ldb, c, ldc, rwork)
    deallocate(rwork, stat=i_stat)
end subroutine
!> Modern interface for [[f77_lacrm:f77_lacrm]].
!> See also: [[mfi_lacrm]], [[f77_lacrm]].
!> Performs the complex matrix-matrix operation `C = A * B` where `A` and
!> `C` are complex and `B` is real.
pure subroutine mfi_zlacrm(a, b, c)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(out) :: c(:,:)
    integer :: m, n, lda, ldb, ldc, i_stat
    real(REAL64), allocatable :: rwork(:)
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    ldb = max(1,size(b,1))
    ldc = max(1,size(c,1))
    if (size(b,1) /= n .or. size(b,2) /= n .or. size(c,1) /= m .or. size(c,2) /= n) then
        error stop "mfi_zlacrm: invalid argument sizes"
    end if
    if (m == 0 .or. n == 0) return
    allocate(rwork(2*m*n), stat=i_stat)
    if (i_stat /= 0) then
        error stop "mfi_zlacrm: allocation failed"
    end if
    call f77_lacrm(m, n, a, lda, b, ldb, c, ldc, rwork)
    deallocate(rwork, stat=i_stat)
end subroutine
end module

