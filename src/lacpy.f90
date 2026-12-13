module mfi_lapack_lacpy
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LACPY.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lacpy:slacpy]], [[f77_lacpy:dlacpy]], [[f77_lacpy:clacpy]], [[f77_lacpy:zlacpy]].
interface mfi_lacpy
    module procedure :: mfi_slacpy
    module procedure :: mfi_dlacpy
    module procedure :: mfi_clacpy
    module procedure :: mfi_zlacpy
end interface

contains

!> Modern interface for [[f77_lacpy:f77_lacpy]].
!> See also: [[mfi_lacpy]], [[f77_lacpy]].
!> Copies the matrix `a` into `b`. `uplo` (`'A'` default) selects the whole
!> matrix, or only the upper (`'U'`) or lower (`'L'`) triangle (the rest of
!> `b` is untouched).
!>
!> `info` is `0` on success and `-1001` for an invalid `uplo` or a `b`
!> smaller than `a`.
pure subroutine mfi_slacpy(a, b, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldb
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'A'
    end if
    if (index('AaUuLl', local_uplo) == 0 .or. size(b,1) < m .or. size(b,2) < n) then
        local_info = -1001
    else if (m == 0 .or. n == 0) then
        local_info = 0
    else
        call f77_lacpy(local_uplo, m, n, a, lda, b, ldb)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lacpy', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lacpy:f77_lacpy]].
!> See also: [[mfi_lacpy]], [[f77_lacpy]].
!> Copies the matrix `a` into `b`. `uplo` (`'A'` default) selects the whole
!> matrix, or only the upper (`'U'`) or lower (`'L'`) triangle (the rest of
!> `b` is untouched).
!>
!> `info` is `0` on success and `-1001` for an invalid `uplo` or a `b`
!> smaller than `a`.
pure subroutine mfi_dlacpy(a, b, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldb
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'A'
    end if
    if (index('AaUuLl', local_uplo) == 0 .or. size(b,1) < m .or. size(b,2) < n) then
        local_info = -1001
    else if (m == 0 .or. n == 0) then
        local_info = 0
    else
        call f77_lacpy(local_uplo, m, n, a, lda, b, ldb)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lacpy', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lacpy:f77_lacpy]].
!> See also: [[mfi_lacpy]], [[f77_lacpy]].
!> Copies the matrix `a` into `b`. `uplo` (`'A'` default) selects the whole
!> matrix, or only the upper (`'U'`) or lower (`'L'`) triangle (the rest of
!> `b` is untouched).
!>
!> `info` is `0` on success and `-1001` for an invalid `uplo` or a `b`
!> smaller than `a`.
pure subroutine mfi_clacpy(a, b, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldb
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'A'
    end if
    if (index('AaUuLl', local_uplo) == 0 .or. size(b,1) < m .or. size(b,2) < n) then
        local_info = -1001
    else if (m == 0 .or. n == 0) then
        local_info = 0
    else
        call f77_lacpy(local_uplo, m, n, a, lda, b, ldb)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lacpy', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lacpy:f77_lacpy]].
!> See also: [[mfi_lacpy]], [[f77_lacpy]].
!> Copies the matrix `a` into `b`. `uplo` (`'A'` default) selects the whole
!> matrix, or only the upper (`'U'`) or lower (`'L'`) triangle (the rest of
!> `b` is untouched).
!>
!> `info` is `0` on success and `-1001` for an invalid `uplo` or a `b`
!> smaller than `a`.
pure subroutine mfi_zlacpy(a, b, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldb
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'A'
    end if
    if (index('AaUuLl', local_uplo) == 0 .or. size(b,1) < m .or. size(b,2) < n) then
        local_info = -1001
    else if (m == 0 .or. n == 0) then
        local_info = 0
    else
        call f77_lacpy(local_uplo, m, n, a, lda, b, ldb)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lacpy', local_info)
    end if
end subroutine
end module

