module mfi_lapack_latbs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LATBS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_latbs:slatbs]], [[f77_latbs:dlatbs]], [[f77_latbs:clatbs]], [[f77_latbs:zlatbs]].
interface mfi_latbs
    module procedure :: mfi_slatbs
    module procedure :: mfi_dlatbs
    module procedure :: mfi_clatbs
    module procedure :: mfi_zlatbs
end interface

contains

!> Modern interface for [[f77_latbs:f77_latbs]].
!> See also: [[mfi_latbs]], [[f77_latbs]].
!> Solves the triangular band system \( A x = s b \) with `a` stored in
!> band form (`ab`, `kd` = number of sub/superdiagonals, `n = size(x)`),
!> scaling by `scale` (usually `<= 1`) when needed to avoid overflow.
!>
!> `uplo`/`diag`/`trans`/`normin` default to `'U'`/`'N'`/`'N'`/`'N'`
!> (`'C'` is the conjugate transpose for complex types). `cnorm`
!> (optional, length `n`, inout) is required when `normin='Y'`.
!>
!> `info < 0` reports an illegal argument; a singular `a` yields
!> `scale = 0`.
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> selector, invalid `kd`, short `ab`, or `normin='Y'` without `cnorm`).
pure subroutine mfi_slatbs(ab, x, kd, uplo, trans, diag, normin, cnorm, scale, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(inout) :: x(:)
    integer, intent(in) :: kd
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: normin
    character :: local_normin
    real(REAL32), intent(inout), optional :: cnorm(:)
    real(REAL32), intent(out), optional :: scale
    real(REAL32) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, allocation_status, deallocation_status
    real(REAL32), allocatable :: work_cnorm(:)
    n = size(x)
    ldab = max(1,size(ab,1))
    local_scale = 1.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(normin)) then
        local_normin = normin
    else
        local_normin = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. index('NnYy', local_normin) == 0) then
        local_info = -1001
    else if (kd < 0 .or. size(ab,1) < kd+1) then
        local_info = -1001
    else if (size(ab,2) < n) then
        local_info = -1001
    else if (present(cnorm)) then
        if (size(cnorm) < n) then
            local_info = -1001
        else
            call f77_latbs(local_uplo, local_trans, local_diag, local_normin, n, kd, ab, ldab, x, local_scale, cnorm, local_info)
        end if
    else if (local_normin == 'Y' .or. local_normin == 'y') then
        local_info = -1001
    else
        allocate(work_cnorm(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_latbs(local_uplo, local_trans, local_diag, local_normin, n, kd, ab, ldab, x, local_scale, work_cnorm,&
                & local_info)
            deallocate(work_cnorm, stat=deallocation_status)
        else
            local_info = -1000
        end if
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_latbs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_latbs:f77_latbs]].
!> See also: [[mfi_latbs]], [[f77_latbs]].
!> Solves the triangular band system \( A x = s b \) with `a` stored in
!> band form (`ab`, `kd` = number of sub/superdiagonals, `n = size(x)`),
!> scaling by `scale` (usually `<= 1`) when needed to avoid overflow.
!>
!> `uplo`/`diag`/`trans`/`normin` default to `'U'`/`'N'`/`'N'`/`'N'`
!> (`'C'` is the conjugate transpose for complex types). `cnorm`
!> (optional, length `n`, inout) is required when `normin='Y'`.
!>
!> `info < 0` reports an illegal argument; a singular `a` yields
!> `scale = 0`.
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> selector, invalid `kd`, short `ab`, or `normin='Y'` without `cnorm`).
pure subroutine mfi_dlatbs(ab, x, kd, uplo, trans, diag, normin, cnorm, scale, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(inout) :: x(:)
    integer, intent(in) :: kd
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: normin
    character :: local_normin
    real(REAL64), intent(inout), optional :: cnorm(:)
    real(REAL64), intent(out), optional :: scale
    real(REAL64) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, allocation_status, deallocation_status
    real(REAL64), allocatable :: work_cnorm(:)
    n = size(x)
    ldab = max(1,size(ab,1))
    local_scale = 1.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(normin)) then
        local_normin = normin
    else
        local_normin = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. index('NnYy', local_normin) == 0) then
        local_info = -1001
    else if (kd < 0 .or. size(ab,1) < kd+1) then
        local_info = -1001
    else if (size(ab,2) < n) then
        local_info = -1001
    else if (present(cnorm)) then
        if (size(cnorm) < n) then
            local_info = -1001
        else
            call f77_latbs(local_uplo, local_trans, local_diag, local_normin, n, kd, ab, ldab, x, local_scale, cnorm, local_info)
        end if
    else if (local_normin == 'Y' .or. local_normin == 'y') then
        local_info = -1001
    else
        allocate(work_cnorm(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_latbs(local_uplo, local_trans, local_diag, local_normin, n, kd, ab, ldab, x, local_scale, work_cnorm,&
                & local_info)
            deallocate(work_cnorm, stat=deallocation_status)
        else
            local_info = -1000
        end if
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_latbs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_latbs:f77_latbs]].
!> See also: [[mfi_latbs]], [[f77_latbs]].
!> Solves the triangular band system \( A x = s b \) with `a` stored in
!> band form (`ab`, `kd` = number of sub/superdiagonals, `n = size(x)`),
!> scaling by `scale` (usually `<= 1`) when needed to avoid overflow.
!>
!> `uplo`/`diag`/`trans`/`normin` default to `'U'`/`'N'`/`'N'`/`'N'`
!> (`'C'` is the conjugate transpose for complex types). `cnorm`
!> (optional, length `n`, inout) is required when `normin='Y'`.
!>
!> `info < 0` reports an illegal argument; a singular `a` yields
!> `scale = 0`.
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> selector, invalid `kd`, short `ab`, or `normin='Y'` without `cnorm`).
pure subroutine mfi_clatbs(ab, x, kd, uplo, trans, diag, normin, cnorm, scale, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    complex(REAL32), intent(inout) :: x(:)
    integer, intent(in) :: kd
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: normin
    character :: local_normin
    real(REAL32), intent(inout), optional :: cnorm(:)
    real(REAL32), intent(out), optional :: scale
    real(REAL32) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, allocation_status, deallocation_status
    real(REAL32), allocatable :: work_cnorm(:)
    n = size(x)
    ldab = max(1,size(ab,1))
    local_scale = 1.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(normin)) then
        local_normin = normin
    else
        local_normin = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. index('NnYy', local_normin) == 0) then
        local_info = -1001
    else if (kd < 0 .or. size(ab,1) < kd+1) then
        local_info = -1001
    else if (size(ab,2) < n) then
        local_info = -1001
    else if (present(cnorm)) then
        if (size(cnorm) < n) then
            local_info = -1001
        else
            call f77_latbs(local_uplo, local_trans, local_diag, local_normin, n, kd, ab, ldab, x, local_scale, cnorm, local_info)
        end if
    else if (local_normin == 'Y' .or. local_normin == 'y') then
        local_info = -1001
    else
        allocate(work_cnorm(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_latbs(local_uplo, local_trans, local_diag, local_normin, n, kd, ab, ldab, x, local_scale, work_cnorm,&
                & local_info)
            deallocate(work_cnorm, stat=deallocation_status)
        else
            local_info = -1000
        end if
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_latbs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_latbs:f77_latbs]].
!> See also: [[mfi_latbs]], [[f77_latbs]].
!> Solves the triangular band system \( A x = s b \) with `a` stored in
!> band form (`ab`, `kd` = number of sub/superdiagonals, `n = size(x)`),
!> scaling by `scale` (usually `<= 1`) when needed to avoid overflow.
!>
!> `uplo`/`diag`/`trans`/`normin` default to `'U'`/`'N'`/`'N'`/`'N'`
!> (`'C'` is the conjugate transpose for complex types). `cnorm`
!> (optional, length `n`, inout) is required when `normin='Y'`.
!>
!> `info < 0` reports an illegal argument; a singular `a` yields
!> `scale = 0`.
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> selector, invalid `kd`, short `ab`, or `normin='Y'` without `cnorm`).
pure subroutine mfi_zlatbs(ab, x, kd, uplo, trans, diag, normin, cnorm, scale, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    complex(REAL64), intent(inout) :: x(:)
    integer, intent(in) :: kd
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: normin
    character :: local_normin
    real(REAL64), intent(inout), optional :: cnorm(:)
    real(REAL64), intent(out), optional :: scale
    real(REAL64) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, allocation_status, deallocation_status
    real(REAL64), allocatable :: work_cnorm(:)
    n = size(x)
    ldab = max(1,size(ab,1))
    local_scale = 1.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(normin)) then
        local_normin = normin
    else
        local_normin = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. index('NnYy', local_normin) == 0) then
        local_info = -1001
    else if (kd < 0 .or. size(ab,1) < kd+1) then
        local_info = -1001
    else if (size(ab,2) < n) then
        local_info = -1001
    else if (present(cnorm)) then
        if (size(cnorm) < n) then
            local_info = -1001
        else
            call f77_latbs(local_uplo, local_trans, local_diag, local_normin, n, kd, ab, ldab, x, local_scale, cnorm, local_info)
        end if
    else if (local_normin == 'Y' .or. local_normin == 'y') then
        local_info = -1001
    else
        allocate(work_cnorm(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_latbs(local_uplo, local_trans, local_diag, local_normin, n, kd, ab, ldab, x, local_scale, work_cnorm,&
                & local_info)
            deallocate(work_cnorm, stat=deallocation_status)
        else
            local_info = -1000
        end if
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_latbs', local_info)
    end if
end subroutine
end module

