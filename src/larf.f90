module mfi_lapack_larf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LARF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_larf:slarf]], [[f77_larf:dlarf]], [[f77_larf:clarf]], [[f77_larf:zlarf]].
interface mfi_larf
    module procedure :: mfi_slarf
    module procedure :: mfi_dlarf
    module procedure :: mfi_clarf
    module procedure :: mfi_zlarf
end interface

contains

!> Modern interface for [[f77_larf:f77_larf]].
!> See also: [[mfi_larf]], [[f77_larf]].
!> Applies the elementary reflector \( H = I - \tau v v^T \) ( \( v v^H \)
!> for complex types) to the matrix `c` from the left (`side='L'`, the
!> default) or the right (`side='R'`). `v` is the reflector vector (length
!> at least `m` for `'L'`, `n` for `'R'`) with unit stride.
!>
!> `info` is `0` on success and `-1001` for an invalid `side` or a `v` that
!> is too short; without `info` the error is reported through `mfi_error`
!> (as in the rest of the library).
pure subroutine mfi_slarf(v, tau, c, side, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: v(:)
    real(REAL32), intent(in) :: tau
    real(REAL32), intent(inout) :: c(:,:)
    character, intent(in), optional :: side
    character :: local_side
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, ldc
    real(REAL32) :: work(max(1, max(size(c,1), size(c,2))))
    m = size(c,1)
    n = size(c,2)
    ldc = max(1,m)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (index('LlRr', local_side) == 0) then
        local_info = -1001
    else if ((local_side == 'L' .or. local_side == 'l') .and. size(v) < m) then
        local_info = -1001
    else if ((local_side == 'R' .or. local_side == 'r') .and. size(v) < n) then
        local_info = -1001
    else
        call f77_larf(local_side, m, n, v, 1, tau, c, ldc, work)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_larf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_larf:f77_larf]].
!> See also: [[mfi_larf]], [[f77_larf]].
!> Applies the elementary reflector \( H = I - \tau v v^T \) ( \( v v^H \)
!> for complex types) to the matrix `c` from the left (`side='L'`, the
!> default) or the right (`side='R'`). `v` is the reflector vector (length
!> at least `m` for `'L'`, `n` for `'R'`) with unit stride.
!>
!> `info` is `0` on success and `-1001` for an invalid `side` or a `v` that
!> is too short; without `info` the error is reported through `mfi_error`
!> (as in the rest of the library).
pure subroutine mfi_dlarf(v, tau, c, side, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: v(:)
    real(REAL64), intent(in) :: tau
    real(REAL64), intent(inout) :: c(:,:)
    character, intent(in), optional :: side
    character :: local_side
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, ldc
    real(REAL64) :: work(max(1, max(size(c,1), size(c,2))))
    m = size(c,1)
    n = size(c,2)
    ldc = max(1,m)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (index('LlRr', local_side) == 0) then
        local_info = -1001
    else if ((local_side == 'L' .or. local_side == 'l') .and. size(v) < m) then
        local_info = -1001
    else if ((local_side == 'R' .or. local_side == 'r') .and. size(v) < n) then
        local_info = -1001
    else
        call f77_larf(local_side, m, n, v, 1, tau, c, ldc, work)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_larf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_larf:f77_larf]].
!> See also: [[mfi_larf]], [[f77_larf]].
!> Applies the elementary reflector \( H = I - \tau v v^T \) ( \( v v^H \)
!> for complex types) to the matrix `c` from the left (`side='L'`, the
!> default) or the right (`side='R'`). `v` is the reflector vector (length
!> at least `m` for `'L'`, `n` for `'R'`) with unit stride.
!>
!> `info` is `0` on success and `-1001` for an invalid `side` or a `v` that
!> is too short; without `info` the error is reported through `mfi_error`
!> (as in the rest of the library).
pure subroutine mfi_clarf(v, tau, c, side, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: v(:)
    complex(REAL32), intent(in) :: tau
    complex(REAL32), intent(inout) :: c(:,:)
    character, intent(in), optional :: side
    character :: local_side
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, ldc
    complex(REAL32) :: work(max(1, max(size(c,1), size(c,2))))
    m = size(c,1)
    n = size(c,2)
    ldc = max(1,m)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (index('LlRr', local_side) == 0) then
        local_info = -1001
    else if ((local_side == 'L' .or. local_side == 'l') .and. size(v) < m) then
        local_info = -1001
    else if ((local_side == 'R' .or. local_side == 'r') .and. size(v) < n) then
        local_info = -1001
    else
        call f77_larf(local_side, m, n, v, 1, tau, c, ldc, work)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_larf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_larf:f77_larf]].
!> See also: [[mfi_larf]], [[f77_larf]].
!> Applies the elementary reflector \( H = I - \tau v v^T \) ( \( v v^H \)
!> for complex types) to the matrix `c` from the left (`side='L'`, the
!> default) or the right (`side='R'`). `v` is the reflector vector (length
!> at least `m` for `'L'`, `n` for `'R'`) with unit stride.
!>
!> `info` is `0` on success and `-1001` for an invalid `side` or a `v` that
!> is too short; without `info` the error is reported through `mfi_error`
!> (as in the rest of the library).
pure subroutine mfi_zlarf(v, tau, c, side, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: v(:)
    complex(REAL64), intent(in) :: tau
    complex(REAL64), intent(inout) :: c(:,:)
    character, intent(in), optional :: side
    character :: local_side
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, ldc
    complex(REAL64) :: work(max(1, max(size(c,1), size(c,2))))
    m = size(c,1)
    n = size(c,2)
    ldc = max(1,m)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (index('LlRr', local_side) == 0) then
        local_info = -1001
    else if ((local_side == 'L' .or. local_side == 'l') .and. size(v) < m) then
        local_info = -1001
    else if ((local_side == 'R' .or. local_side == 'r') .and. size(v) < n) then
        local_info = -1001
    else
        call f77_larf(local_side, m, n, v, 1, tau, c, ldc, work)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_larf', local_info)
    end if
end subroutine
end module

