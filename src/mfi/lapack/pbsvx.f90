module mfi_lapack_pbsvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PBSVX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbsvx:spbsvx]], [[f77_pbsvx:dpbsvx]], [[f77_pbsvx:cpbsvx]], [[f77_pbsvx:zpbsvx]].
interface mfi_pbsvx
    module procedure :: mfi_spbsvx
    module procedure :: mfi_dpbsvx
    module procedure :: mfi_cpbsvx
    module procedure :: mfi_zpbsvx
end interface

contains

!> Modern interface for [[f77_pbsvx:f77_pbsvx]].
!> See also: [[mfi_pbsvx]], [[f77_pbsvx]].
!> Solves the positive definite banded system \( A X = B \) and estimates
!> the reciprocal condition number and the forward/backward error bounds.
!> `ab` is the band storage `(kd+1, n)` with `kd = size(ab,1)-1`.
!>
!> `ab` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `ab` or `b`.
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `ab`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `afb` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is an input when `fact='F'` and is set on
!> output otherwise (it must therefore be defined by the caller when
!> passed); `s` is only set on the `'E'` path (when equilibration
!> triggers), and is an input when `fact='F'` with `equed='Y'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_spbsvx(ab, b, x, rcond, uplo, fact, equed, s, afb, ferr, berr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL32),         intent(inout), optional, target :: s(:)
    real(REAL32),         intent(inout), optional, target :: afb(:,:)
    real(REAL32),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, kd, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:), local_afb(:,:)
    real(REAL32), pointer :: local_s(:), local_ferr(:), local_berr(:)
    integer,     pointer :: iwork(:)
    local_afb => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afb)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(afb)) then
        if (size(afb,1) < kd+1 .or. size(afb,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_afb => afb
    else
        allocate(local_afb(max(1,kd+1), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldafb = max(1,size(local_afb,1))

    if (present(s)) then
        if (size(s) < n) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_pbsvx(local_fact, local_uplo, n, kd, nrhs, ab, ldab, local_afb, &
                      ldafb, local_equed, local_s, b, ldb, x, ldx, rcond, &
                      local_ferr, local_berr, work, iwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(afb) .and. associated(local_afb)) &
        deallocate(local_afb, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbsvx:f77_pbsvx]].
!> See also: [[mfi_pbsvx]], [[f77_pbsvx]].
!> Solves the positive definite banded system \( A X = B \) and estimates
!> the reciprocal condition number and the forward/backward error bounds.
!> `ab` is the band storage `(kd+1, n)` with `kd = size(ab,1)-1`.
!>
!> `ab` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `ab` or `b`.
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `ab`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `afb` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is an input when `fact='F'` and is set on
!> output otherwise (it must therefore be defined by the caller when
!> passed); `s` is only set on the `'E'` path (when equilibration
!> triggers), and is an input when `fact='F'` with `equed='Y'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dpbsvx(ab, b, x, rcond, uplo, fact, equed, s, afb, ferr, berr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL64),         intent(inout), optional, target :: s(:)
    real(REAL64),         intent(inout), optional, target :: afb(:,:)
    real(REAL64),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, kd, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:), local_afb(:,:)
    real(REAL64), pointer :: local_s(:), local_ferr(:), local_berr(:)
    integer,     pointer :: iwork(:)
    local_afb => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afb)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(afb)) then
        if (size(afb,1) < kd+1 .or. size(afb,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_afb => afb
    else
        allocate(local_afb(max(1,kd+1), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldafb = max(1,size(local_afb,1))

    if (present(s)) then
        if (size(s) < n) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_pbsvx(local_fact, local_uplo, n, kd, nrhs, ab, ldab, local_afb, &
                      ldafb, local_equed, local_s, b, ldb, x, ldx, rcond, &
                      local_ferr, local_berr, work, iwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(afb) .and. associated(local_afb)) &
        deallocate(local_afb, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbsvx:f77_pbsvx]].
!> See also: [[mfi_pbsvx]], [[f77_pbsvx]].
!> Solves the positive definite banded system \( A X = B \) and estimates
!> the reciprocal condition number and the forward/backward error bounds.
!> `ab` is the band storage `(kd+1, n)` with `kd = size(ab,1)-1`.
!>
!> `ab` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `ab` or `b`.
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `ab`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `afb` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is an input when `fact='F'` and is set on
!> output otherwise (it must therefore be defined by the caller when
!> passed); `s` is only set on the `'E'` path (when equilibration
!> triggers), and is an input when `fact='F'` with `equed='Y'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cpbsvx(ab, b, x, rcond, uplo, fact, equed, s, afb, ferr, berr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ab(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL32),         intent(inout), optional, target :: s(:)
    complex(REAL32),         intent(inout), optional, target :: afb(:,:)
    real(REAL32),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, kd, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:), local_afb(:,:)
    real(REAL32), pointer :: local_s(:), local_ferr(:), local_berr(:)
    real(REAL32), pointer :: rwork(:)
    local_afb => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afb)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(afb)) then
        if (size(afb,1) < kd+1 .or. size(afb,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_afb => afb
    else
        allocate(local_afb(max(1,kd+1), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldafb = max(1,size(local_afb,1))

    if (present(s)) then
        if (size(s) < n) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_pbsvx(local_fact, local_uplo, n, kd, nrhs, ab, ldab, local_afb, &
                      ldafb, local_equed, local_s, b, ldb, x, ldx, rcond, &
                      local_ferr, local_berr, work, rwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(afb) .and. associated(local_afb)) &
        deallocate(local_afb, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbsvx:f77_pbsvx]].
!> See also: [[mfi_pbsvx]], [[f77_pbsvx]].
!> Solves the positive definite banded system \( A X = B \) and estimates
!> the reciprocal condition number and the forward/backward error bounds.
!> `ab` is the band storage `(kd+1, n)` with `kd = size(ab,1)-1`.
!>
!> `ab` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `ab` or `b`.
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `ab`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `afb` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is an input when `fact='F'` and is set on
!> output otherwise (it must therefore be defined by the caller when
!> passed); `s` is only set on the `'E'` path (when equilibration
!> triggers), and is an input when `fact='F'` with `equed='Y'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zpbsvx(ab, b, x, rcond, uplo, fact, equed, s, afb, ferr, berr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ab(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL64),         intent(inout), optional, target :: s(:)
    complex(REAL64),         intent(inout), optional, target :: afb(:,:)
    real(REAL64),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, kd, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:), local_afb(:,:)
    real(REAL64), pointer :: local_s(:), local_ferr(:), local_berr(:)
    real(REAL64), pointer :: rwork(:)
    local_afb => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afb)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(afb)) then
        if (size(afb,1) < kd+1 .or. size(afb,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_afb => afb
    else
        allocate(local_afb(max(1,kd+1), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldafb = max(1,size(local_afb,1))

    if (present(s)) then
        if (size(s) < n) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_pbsvx(local_fact, local_uplo, n, kd, nrhs, ab, ldab, local_afb, &
                      ldafb, local_equed, local_s, b, ldb, x, ldx, rcond, &
                      local_ferr, local_berr, work, rwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(afb) .and. associated(local_afb)) &
        deallocate(local_afb, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsvx', local_info)
    end if
end subroutine
end module

