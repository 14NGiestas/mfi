module mfi_lapack_lasr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LASR.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lasr:slasr]], [[f77_lasr:dlasr]], [[f77_lasr:clasr]], [[f77_lasr:zlasr]].
interface mfi_lasr
    module procedure :: mfi_slasr
    module procedure :: mfi_dlasr
    module procedure :: mfi_clasr
    module procedure :: mfi_zlasr
end interface

contains

!> Modern interface for [[f77_lasr:f77_lasr]].
!> See also: [[mfi_lasr]], [[f77_lasr]].
!> Applies a sequence of plane rotations to a matrix.
!> `side` (`'L'`/`'R'`, default `'L'`) selects left/right application,
!> `pivot` (`'V'`/`'T'`/`'B'`, default `'V'`) selects variable/top/bottom
!> pivot, and `direct` (`'F'`/`'B'`, default `'F'`) selects forward/backward
!> ordering. `c` and `s` hold the rotation cosines/sines and must have length
!> at least `m-1` for left application or `n-1` for right application.
pure subroutine mfi_slasr(a, c, s, side, pivot, direct)
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: c(:)
    real(REAL32), intent(in) :: s(:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: pivot
    character :: local_pivot
    character, intent(in), optional :: direct
    character :: local_direct
    integer :: m, n, lda, nrot
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(pivot)) then
        local_pivot = pivot
    else
        local_pivot = 'V'
    end if
    if (present(direct)) then
        local_direct = direct
    else
        local_direct = 'F'
    end if
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    select case (local_side)
    case ('L','l')
        nrot = max(0,m-1)
    case ('R','r')
        nrot = max(0,n-1)
    case default
        error stop "mfi_slasr: invalid side"
    end select
    select case (local_pivot)
    case ('V','v','T','t','B','b')
        continue
    case default
        error stop "mfi_slasr: invalid pivot"
    end select
    select case (local_direct)
    case ('F','f','B','b')
        continue
    case default
        error stop "mfi_slasr: invalid direct"
    end select
    if (size(c) < nrot .or. size(s) < nrot) then
        error stop "mfi_slasr: invalid c/s size"
    end if
    if (m == 0 .or. n == 0) return
    call f77_lasr(local_side, local_pivot, local_direct, m, n, c, s, a, lda)
end subroutine
!> Modern interface for [[f77_lasr:f77_lasr]].
!> See also: [[mfi_lasr]], [[f77_lasr]].
!> Applies a sequence of plane rotations to a matrix.
!> `side` (`'L'`/`'R'`, default `'L'`) selects left/right application,
!> `pivot` (`'V'`/`'T'`/`'B'`, default `'V'`) selects variable/top/bottom
!> pivot, and `direct` (`'F'`/`'B'`, default `'F'`) selects forward/backward
!> ordering. `c` and `s` hold the rotation cosines/sines and must have length
!> at least `m-1` for left application or `n-1` for right application.
pure subroutine mfi_dlasr(a, c, s, side, pivot, direct)
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: c(:)
    real(REAL64), intent(in) :: s(:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: pivot
    character :: local_pivot
    character, intent(in), optional :: direct
    character :: local_direct
    integer :: m, n, lda, nrot
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(pivot)) then
        local_pivot = pivot
    else
        local_pivot = 'V'
    end if
    if (present(direct)) then
        local_direct = direct
    else
        local_direct = 'F'
    end if
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    select case (local_side)
    case ('L','l')
        nrot = max(0,m-1)
    case ('R','r')
        nrot = max(0,n-1)
    case default
        error stop "mfi_dlasr: invalid side"
    end select
    select case (local_pivot)
    case ('V','v','T','t','B','b')
        continue
    case default
        error stop "mfi_dlasr: invalid pivot"
    end select
    select case (local_direct)
    case ('F','f','B','b')
        continue
    case default
        error stop "mfi_dlasr: invalid direct"
    end select
    if (size(c) < nrot .or. size(s) < nrot) then
        error stop "mfi_dlasr: invalid c/s size"
    end if
    if (m == 0 .or. n == 0) return
    call f77_lasr(local_side, local_pivot, local_direct, m, n, c, s, a, lda)
end subroutine
!> Modern interface for [[f77_lasr:f77_lasr]].
!> See also: [[mfi_lasr]], [[f77_lasr]].
!> Applies a sequence of plane rotations to a matrix.
!> `side` (`'L'`/`'R'`, default `'L'`) selects left/right application,
!> `pivot` (`'V'`/`'T'`/`'B'`, default `'V'`) selects variable/top/bottom
!> pivot, and `direct` (`'F'`/`'B'`, default `'F'`) selects forward/backward
!> ordering. `c` and `s` hold the rotation cosines/sines and must have length
!> at least `m-1` for left application or `n-1` for right application.
pure subroutine mfi_clasr(a, c, s, side, pivot, direct)
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: c(:)
    real(REAL32), intent(in) :: s(:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: pivot
    character :: local_pivot
    character, intent(in), optional :: direct
    character :: local_direct
    integer :: m, n, lda, nrot
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(pivot)) then
        local_pivot = pivot
    else
        local_pivot = 'V'
    end if
    if (present(direct)) then
        local_direct = direct
    else
        local_direct = 'F'
    end if
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    select case (local_side)
    case ('L','l')
        nrot = max(0,m-1)
    case ('R','r')
        nrot = max(0,n-1)
    case default
        error stop "mfi_clasr: invalid side"
    end select
    select case (local_pivot)
    case ('V','v','T','t','B','b')
        continue
    case default
        error stop "mfi_clasr: invalid pivot"
    end select
    select case (local_direct)
    case ('F','f','B','b')
        continue
    case default
        error stop "mfi_clasr: invalid direct"
    end select
    if (size(c) < nrot .or. size(s) < nrot) then
        error stop "mfi_clasr: invalid c/s size"
    end if
    if (m == 0 .or. n == 0) return
    call f77_lasr(local_side, local_pivot, local_direct, m, n, c, s, a, lda)
end subroutine
!> Modern interface for [[f77_lasr:f77_lasr]].
!> See also: [[mfi_lasr]], [[f77_lasr]].
!> Applies a sequence of plane rotations to a matrix.
!> `side` (`'L'`/`'R'`, default `'L'`) selects left/right application,
!> `pivot` (`'V'`/`'T'`/`'B'`, default `'V'`) selects variable/top/bottom
!> pivot, and `direct` (`'F'`/`'B'`, default `'F'`) selects forward/backward
!> ordering. `c` and `s` hold the rotation cosines/sines and must have length
!> at least `m-1` for left application or `n-1` for right application.
pure subroutine mfi_zlasr(a, c, s, side, pivot, direct)
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: c(:)
    real(REAL64), intent(in) :: s(:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: pivot
    character :: local_pivot
    character, intent(in), optional :: direct
    character :: local_direct
    integer :: m, n, lda, nrot
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(pivot)) then
        local_pivot = pivot
    else
        local_pivot = 'V'
    end if
    if (present(direct)) then
        local_direct = direct
    else
        local_direct = 'F'
    end if
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    select case (local_side)
    case ('L','l')
        nrot = max(0,m-1)
    case ('R','r')
        nrot = max(0,n-1)
    case default
        error stop "mfi_zlasr: invalid side"
    end select
    select case (local_pivot)
    case ('V','v','T','t','B','b')
        continue
    case default
        error stop "mfi_zlasr: invalid pivot"
    end select
    select case (local_direct)
    case ('F','f','B','b')
        continue
    case default
        error stop "mfi_zlasr: invalid direct"
    end select
    if (size(c) < nrot .or. size(s) < nrot) then
        error stop "mfi_zlasr: invalid c/s size"
    end if
    if (m == 0 .or. n == 0) return
    call f77_lasr(local_side, local_pivot, local_direct, m, n, c, s, a, lda)
end subroutine
end module

