module mfi_lapack_gesc2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GESC2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gesc2:sgesc2]], [[f77_gesc2:dgesc2]], [[f77_gesc2:cgesc2]], [[f77_gesc2:zgesc2]].
interface mfi_gesc2
    module procedure :: mfi_sgesc2
    module procedure :: mfi_dgesc2
    module procedure :: mfi_cgesc2
    module procedure :: mfi_zgesc2
end interface

contains

!> Modern interface for [[f77_gesc2:f77_gesc2]].
!> See also: [[mfi_gesc2]], [[f77_gesc2]].
!> Solves \( A x = b \) using the LU factors and complete-pivoting
!> permutations from `mfi_getc2`: `rhs` (at least `n`) is overwritten with
!> `x` and `scale` receives the scaling factor, so the computed solution
!> satisfies `a * x = scale * b`.
!>
!> `a` (the factors), `ipiv` and `jpiv` are not modified. `info` is an MFI
!> extension (LAPACK has none here): it is `0` on success and `-1001` for
!> an invalid wrapper argument.
pure subroutine mfi_sgesc2(a, rhs, ipiv, jpiv, scale, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(inout) :: rhs(:)
    integer, intent(in) :: ipiv(:)
    integer, intent(in) :: jpiv(:)
    real(REAL32), intent(out) :: scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    scale = 0.0_wp
    if (size(a,1) < n .or. size(rhs) < n .or. size(ipiv) < n .or. size(jpiv) < n) then
        local_info = -1001
    else
        local_info = 0
        if (n > 0) then
            call f77_gesc2(n, a, lda, rhs, ipiv, jpiv, scale)
        else
            scale = 1.0_wp
        end if
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesc2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesc2:f77_gesc2]].
!> See also: [[mfi_gesc2]], [[f77_gesc2]].
!> Solves \( A x = b \) using the LU factors and complete-pivoting
!> permutations from `mfi_getc2`: `rhs` (at least `n`) is overwritten with
!> `x` and `scale` receives the scaling factor, so the computed solution
!> satisfies `a * x = scale * b`.
!>
!> `a` (the factors), `ipiv` and `jpiv` are not modified. `info` is an MFI
!> extension (LAPACK has none here): it is `0` on success and `-1001` for
!> an invalid wrapper argument.
pure subroutine mfi_dgesc2(a, rhs, ipiv, jpiv, scale, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(inout) :: rhs(:)
    integer, intent(in) :: ipiv(:)
    integer, intent(in) :: jpiv(:)
    real(REAL64), intent(out) :: scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    scale = 0.0_wp
    if (size(a,1) < n .or. size(rhs) < n .or. size(ipiv) < n .or. size(jpiv) < n) then
        local_info = -1001
    else
        local_info = 0
        if (n > 0) then
            call f77_gesc2(n, a, lda, rhs, ipiv, jpiv, scale)
        else
            scale = 1.0_wp
        end if
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesc2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesc2:f77_gesc2]].
!> See also: [[mfi_gesc2]], [[f77_gesc2]].
!> Solves \( A x = b \) using the LU factors and complete-pivoting
!> permutations from `mfi_getc2`: `rhs` (at least `n`) is overwritten with
!> `x` and `scale` receives the scaling factor, so the computed solution
!> satisfies `a * x = scale * b`.
!>
!> `a` (the factors), `ipiv` and `jpiv` are not modified. `info` is an MFI
!> extension (LAPACK has none here): it is `0` on success and `-1001` for
!> an invalid wrapper argument.
pure subroutine mfi_cgesc2(a, rhs, ipiv, jpiv, scale, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(inout) :: rhs(:)
    integer, intent(in) :: ipiv(:)
    integer, intent(in) :: jpiv(:)
    real(REAL32), intent(out) :: scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    scale = 0.0_wp
    if (size(a,1) < n .or. size(rhs) < n .or. size(ipiv) < n .or. size(jpiv) < n) then
        local_info = -1001
    else
        local_info = 0
        if (n > 0) then
            call f77_gesc2(n, a, lda, rhs, ipiv, jpiv, scale)
        else
            scale = 1.0_wp
        end if
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesc2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesc2:f77_gesc2]].
!> See also: [[mfi_gesc2]], [[f77_gesc2]].
!> Solves \( A x = b \) using the LU factors and complete-pivoting
!> permutations from `mfi_getc2`: `rhs` (at least `n`) is overwritten with
!> `x` and `scale` receives the scaling factor, so the computed solution
!> satisfies `a * x = scale * b`.
!>
!> `a` (the factors), `ipiv` and `jpiv` are not modified. `info` is an MFI
!> extension (LAPACK has none here): it is `0` on success and `-1001` for
!> an invalid wrapper argument.
pure subroutine mfi_zgesc2(a, rhs, ipiv, jpiv, scale, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(inout) :: rhs(:)
    integer, intent(in) :: ipiv(:)
    integer, intent(in) :: jpiv(:)
    real(REAL64), intent(out) :: scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    scale = 0.0_wp
    if (size(a,1) < n .or. size(rhs) < n .or. size(ipiv) < n .or. size(jpiv) < n) then
        local_info = -1001
    else
        local_info = 0
        if (n > 0) then
            call f77_gesc2(n, a, lda, rhs, ipiv, jpiv, scale)
        else
            scale = 1.0_wp
        end if
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesc2', local_info)
    end if
end subroutine
end module

