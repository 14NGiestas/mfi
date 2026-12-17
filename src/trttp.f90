module mfi_lapack_trttp
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TRTTP.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trttp:strttp]], [[f77_trttp:dtrttp]], [[f77_trttp:ctrttp]], [[f77_trttp:ztrttp]].
interface mfi_trttp
    module procedure :: mfi_strttp
    module procedure :: mfi_dtrttp
    module procedure :: mfi_ctrttp
    module procedure :: mfi_ztrttp
end interface

contains

!> Modern interface for [[f77_trttp:f77_trttp]].
!> See also: [[mfi_trttp]], [[f77_trttp]].
!> Converts a triangular matrix from full storage (`a`, `n x n`) to packed
!> storage (`ap`, `n(n+1)/2` elements).
pure subroutine mfi_strttp(a, ap, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer n
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(a,2)
    if (index('UuLl', local_uplo) == 0 .or. size(a,1) < n) then
        local_info = -1001
    else if (int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_trttp(local_uplo, n, a, max(1,size(a,1)), ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trttp', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trttp:f77_trttp]].
!> See also: [[mfi_trttp]], [[f77_trttp]].
!> Converts a triangular matrix from full storage (`a`, `n x n`) to packed
!> storage (`ap`, `n(n+1)/2` elements).
pure subroutine mfi_dtrttp(a, ap, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer n
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(a,2)
    if (index('UuLl', local_uplo) == 0 .or. size(a,1) < n) then
        local_info = -1001
    else if (int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_trttp(local_uplo, n, a, max(1,size(a,1)), ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trttp', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trttp:f77_trttp]].
!> See also: [[mfi_trttp]], [[f77_trttp]].
!> Converts a triangular matrix from full storage (`a`, `n x n`) to packed
!> storage (`ap`, `n(n+1)/2` elements).
pure subroutine mfi_ctrttp(a, ap, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer n
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(a,2)
    if (index('UuLl', local_uplo) == 0 .or. size(a,1) < n) then
        local_info = -1001
    else if (int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_trttp(local_uplo, n, a, max(1,size(a,1)), ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trttp', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trttp:f77_trttp]].
!> See also: [[mfi_trttp]], [[f77_trttp]].
!> Converts a triangular matrix from full storage (`a`, `n x n`) to packed
!> storage (`ap`, `n(n+1)/2` elements).
pure subroutine mfi_ztrttp(a, ap, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer n
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(a,2)
    if (index('UuLl', local_uplo) == 0 .or. size(a,1) < n) then
        local_info = -1001
    else if (int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_trttp(local_uplo, n, a, max(1,size(a,1)), ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trttp', local_info)
    end if
end subroutine
end module

