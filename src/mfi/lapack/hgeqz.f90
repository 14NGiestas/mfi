module mfi_lapack_hgeqz
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HGEQZ.
!> Supports s, d, c, z.
!> See also:
!> [[f77_hgeqz:shgeqz]], [[f77_hgeqz:dhgeqz]], [[f77_hgeqz:chgeqz]], [[f77_hgeqz:zhgeqz]].
interface mfi_hgeqz
    module procedure :: mfi_shgeqz
    module procedure :: mfi_dhgeqz
    module procedure :: mfi_chgeqz
    module procedure :: mfi_zhgeqz
end interface

contains

!> Modern interface for [[f77_hgeqz:f77_hgeqz]].
!> See also: [[mfi_hgeqz]], [[f77_hgeqz]].
!> Computes the eigenvalues, and optionally the generalized Schur form,
!> of a matrix pair \((H, T)\) already reduced to upper Hessenberg /
!> upper triangular form (for example by a balancing plus `?gghrd`).
!> Real types return the eigenvalues as
!> \( (alphar(j) + i\,alphai(j)) / beta(j) \), complex types as
!> \( alpha(j) / beta(j) \); `beta(j)` may be zero.
!>
!> `job` (default `'S'`) selects eigenvalues only (`'E'`) or also the
!> Schur form (`'S'`). `q`/`z` (at least `n x n`), when present, are
!> updated with the left/right Schur vectors; initialize them to the
!> matrices produced by the reduction (the identity for a fresh start).
!> `ilo`/`ihi` (default `1`/`n`) must match the isolated eigenvalues
!> determined when the pair was balanced.
!>
!> `h` and `t` are overwritten. `info` follows the LAPACK convention
!> (negative: invalid argument, `1:n`: the QZ iteration did not
!> converge, `n+1:2n`: the shift calculation failed); MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_shgeqz(h, t, alphar, alphai, beta, q, z, job, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: h(:,:)
    real(REAL32), intent(inout) :: t(:,:)
    real(REAL32), intent(out) :: alphar(:)
    real(REAL32), intent(out) :: alphai(:)
    real(REAL32), intent(out) :: beta(:)
    real(REAL32), intent(inout), optional, target :: q(:,:), z(:,:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    character :: compq, compz
    integer :: n, ldh, ldt, ldq, ldz, lwork, allocation_status, deallocation_status
    real(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL32), pointer :: local_q(:,:), local_z(:,:), work(:)
    local_q => null()
    local_z => null()
    work => null()
    allocation_status = 0
    n = size(h,2)
    ldh = max(1,size(h,1))
    ldt = max(1,size(t,1))
    if (size(h,1) < n .or. size(t,1) < n .or. size(t,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alphar) < n .or. size(alphai) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(job)) then
        local_job = job
    else
        local_job = 'S'
    end if
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (n > 0 .and. (local_ilo < 1 .or. local_ilo > local_ihi .or. local_ihi > n)) then
        local_info = -1001
        goto 404
    end if
    if (present(q)) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
        compq = 'V'
    else
        local_q => l_a2
        ldq = 1
        compq = 'N'
    end if
    if (present(z)) then
        if (size(z,1) < n .or. size(z,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_z => z
        ldz = max(1,size(z,1))
        compz = 'V'
    else
        local_z => l_b2
        ldz = 1
        compz = 'N'
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hgeqz(local_job, compq, compz, n, local_ilo, local_ihi, h, ldh, t, ldt, &
                      alphar, alphai, beta, local_q, ldq, local_z, ldz, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_hgeqz(local_job, compq, compz, n, local_ilo, local_ihi, h, ldh, t, ldt, &
                          alphar, alphai, beta, local_q, ldq, local_z, ldz, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hgeqz', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hgeqz:f77_hgeqz]].
!> See also: [[mfi_hgeqz]], [[f77_hgeqz]].
!> Computes the eigenvalues, and optionally the generalized Schur form,
!> of a matrix pair \((H, T)\) already reduced to upper Hessenberg /
!> upper triangular form (for example by a balancing plus `?gghrd`).
!> Real types return the eigenvalues as
!> \( (alphar(j) + i\,alphai(j)) / beta(j) \), complex types as
!> \( alpha(j) / beta(j) \); `beta(j)` may be zero.
!>
!> `job` (default `'S'`) selects eigenvalues only (`'E'`) or also the
!> Schur form (`'S'`). `q`/`z` (at least `n x n`), when present, are
!> updated with the left/right Schur vectors; initialize them to the
!> matrices produced by the reduction (the identity for a fresh start).
!> `ilo`/`ihi` (default `1`/`n`) must match the isolated eigenvalues
!> determined when the pair was balanced.
!>
!> `h` and `t` are overwritten. `info` follows the LAPACK convention
!> (negative: invalid argument, `1:n`: the QZ iteration did not
!> converge, `n+1:2n`: the shift calculation failed); MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_dhgeqz(h, t, alphar, alphai, beta, q, z, job, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: h(:,:)
    real(REAL64), intent(inout) :: t(:,:)
    real(REAL64), intent(out) :: alphar(:)
    real(REAL64), intent(out) :: alphai(:)
    real(REAL64), intent(out) :: beta(:)
    real(REAL64), intent(inout), optional, target :: q(:,:), z(:,:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    character :: compq, compz
    integer :: n, ldh, ldt, ldq, ldz, lwork, allocation_status, deallocation_status
    real(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL64), pointer :: local_q(:,:), local_z(:,:), work(:)
    local_q => null()
    local_z => null()
    work => null()
    allocation_status = 0
    n = size(h,2)
    ldh = max(1,size(h,1))
    ldt = max(1,size(t,1))
    if (size(h,1) < n .or. size(t,1) < n .or. size(t,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alphar) < n .or. size(alphai) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(job)) then
        local_job = job
    else
        local_job = 'S'
    end if
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (n > 0 .and. (local_ilo < 1 .or. local_ilo > local_ihi .or. local_ihi > n)) then
        local_info = -1001
        goto 404
    end if
    if (present(q)) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
        compq = 'V'
    else
        local_q => l_a2
        ldq = 1
        compq = 'N'
    end if
    if (present(z)) then
        if (size(z,1) < n .or. size(z,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_z => z
        ldz = max(1,size(z,1))
        compz = 'V'
    else
        local_z => l_b2
        ldz = 1
        compz = 'N'
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hgeqz(local_job, compq, compz, n, local_ilo, local_ihi, h, ldh, t, ldt, &
                      alphar, alphai, beta, local_q, ldq, local_z, ldz, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_hgeqz(local_job, compq, compz, n, local_ilo, local_ihi, h, ldh, t, ldt, &
                          alphar, alphai, beta, local_q, ldq, local_z, ldz, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hgeqz', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hgeqz:f77_hgeqz]].
!> See also: [[mfi_hgeqz]], [[f77_hgeqz]].
!> Computes the eigenvalues, and optionally the generalized Schur form,
!> of a matrix pair \((H, T)\) already reduced to upper Hessenberg /
!> upper triangular form (for example by a balancing plus `?gghrd`).
!> Real types return the eigenvalues as
!> \( (alphar(j) + i\,alphai(j)) / beta(j) \), complex types as
!> \( alpha(j) / beta(j) \); `beta(j)` may be zero.
!>
!> `job` (default `'S'`) selects eigenvalues only (`'E'`) or also the
!> Schur form (`'S'`). `q`/`z` (at least `n x n`), when present, are
!> updated with the left/right Schur vectors; initialize them to the
!> matrices produced by the reduction (the identity for a fresh start).
!> `ilo`/`ihi` (default `1`/`n`) must match the isolated eigenvalues
!> determined when the pair was balanced.
!>
!> `h` and `t` are overwritten. `info` follows the LAPACK convention
!> (negative: invalid argument, `1:n`: the QZ iteration did not
!> converge, `n+1:2n`: the shift calculation failed); MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_chgeqz(h, t, alpha, beta, q, z, job, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: h(:,:)
    complex(REAL32), intent(inout) :: t(:,:)
    complex(REAL32), intent(out) :: alpha(:)
    complex(REAL32), intent(out) :: beta(:)
    complex(REAL32), intent(inout), optional, target :: q(:,:), z(:,:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    character :: compq, compz
    integer :: n, ldh, ldt, ldq, ldz, lwork, allocation_status, deallocation_status
    complex(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL32), pointer :: local_q(:,:), local_z(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    local_q => null()
    local_z => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(h,2)
    ldh = max(1,size(h,1))
    ldt = max(1,size(t,1))
    if (size(h,1) < n .or. size(t,1) < n .or. size(t,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alpha) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(job)) then
        local_job = job
    else
        local_job = 'S'
    end if
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (n > 0 .and. (local_ilo < 1 .or. local_ilo > local_ihi .or. local_ihi > n)) then
        local_info = -1001
        goto 404
    end if
    if (present(q)) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
        compq = 'V'
    else
        local_q => l_a2
        ldq = 1
        compq = 'N'
    end if
    if (present(z)) then
        if (size(z,1) < n .or. size(z,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_z => z
        ldz = max(1,size(z,1))
        compz = 'V'
    else
        local_z => l_b2
        ldz = 1
        compz = 'N'
    end if
    allocate(rwork(max(1,n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hgeqz(local_job, compq, compz, n, local_ilo, local_ihi, h, ldh, t, ldt, &
                      alpha, beta, local_q, ldq, local_z, ldz, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_hgeqz(local_job, compq, compz, n, local_ilo, local_ihi, h, ldh, t, ldt, &
                          alpha, beta, local_q, ldq, local_z, ldz, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hgeqz', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hgeqz:f77_hgeqz]].
!> See also: [[mfi_hgeqz]], [[f77_hgeqz]].
!> Computes the eigenvalues, and optionally the generalized Schur form,
!> of a matrix pair \((H, T)\) already reduced to upper Hessenberg /
!> upper triangular form (for example by a balancing plus `?gghrd`).
!> Real types return the eigenvalues as
!> \( (alphar(j) + i\,alphai(j)) / beta(j) \), complex types as
!> \( alpha(j) / beta(j) \); `beta(j)` may be zero.
!>
!> `job` (default `'S'`) selects eigenvalues only (`'E'`) or also the
!> Schur form (`'S'`). `q`/`z` (at least `n x n`), when present, are
!> updated with the left/right Schur vectors; initialize them to the
!> matrices produced by the reduction (the identity for a fresh start).
!> `ilo`/`ihi` (default `1`/`n`) must match the isolated eigenvalues
!> determined when the pair was balanced.
!>
!> `h` and `t` are overwritten. `info` follows the LAPACK convention
!> (negative: invalid argument, `1:n`: the QZ iteration did not
!> converge, `n+1:2n`: the shift calculation failed); MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_zhgeqz(h, t, alpha, beta, q, z, job, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: h(:,:)
    complex(REAL64), intent(inout) :: t(:,:)
    complex(REAL64), intent(out) :: alpha(:)
    complex(REAL64), intent(out) :: beta(:)
    complex(REAL64), intent(inout), optional, target :: q(:,:), z(:,:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    character :: compq, compz
    integer :: n, ldh, ldt, ldq, ldz, lwork, allocation_status, deallocation_status
    complex(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL64), pointer :: local_q(:,:), local_z(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    local_q => null()
    local_z => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(h,2)
    ldh = max(1,size(h,1))
    ldt = max(1,size(t,1))
    if (size(h,1) < n .or. size(t,1) < n .or. size(t,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alpha) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(job)) then
        local_job = job
    else
        local_job = 'S'
    end if
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (n > 0 .and. (local_ilo < 1 .or. local_ilo > local_ihi .or. local_ihi > n)) then
        local_info = -1001
        goto 404
    end if
    if (present(q)) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
        compq = 'V'
    else
        local_q => l_a2
        ldq = 1
        compq = 'N'
    end if
    if (present(z)) then
        if (size(z,1) < n .or. size(z,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_z => z
        ldz = max(1,size(z,1))
        compz = 'V'
    else
        local_z => l_b2
        ldz = 1
        compz = 'N'
    end if
    allocate(rwork(max(1,n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hgeqz(local_job, compq, compz, n, local_ilo, local_ihi, h, ldh, t, ldt, &
                      alpha, beta, local_q, ldq, local_z, ldz, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_hgeqz(local_job, compq, compz, n, local_ilo, local_ihi, h, ldh, t, ldt, &
                          alpha, beta, local_q, ldq, local_z, ldz, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hgeqz', local_info)
    end if
end subroutine
end module

