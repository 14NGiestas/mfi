module mfi_lapack_gesdd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GESDD.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gesdd:sgesdd]], [[f77_gesdd:dgesdd]], [[f77_gesdd:cgesdd]], [[f77_gesdd:zgesdd]].
interface mfi_gesdd
    module procedure :: mfi_sgesdd
    module procedure :: mfi_dgesdd
    module procedure :: mfi_cgesdd
    module procedure :: mfi_zgesdd
end interface

contains

!> Modern interface for [[f77_gesdd:f77_gesdd]].
!> See also: [[mfi_gesdd]], [[f77_gesdd]].
!> Computes the singular value decomposition using a divide and conquer
!> algorithm: \( A = U \Sigma V^T \) ( \( V^H \) for complex types).
!>
!> `jobz` selects how much is computed (default `'N'`):
!> - `'N'`: singular values only (`u`/`vt` are ignored)
!> - `'A'`: all of `U` (`m x m`) and `VT` (`n x n`)
!> - `'S'`: the first `min(m,n)` singular vectors (`U` is `m x min(m,n)`,
!>   `VT` is `min(m,n) x n`)
!> - `'O'`: if `m >= n`, the first `n` columns of `U` overwrite `A` and
!>   `VT` (`n x n`) is returned; if `m < n`, the first `m` rows of `V^H`
!>   overwrite `A` and `U` (`m x m`) is returned
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: SVD did not converge); MFI's own errors use
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sgesdd(a, s, u, vt, jobz, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: s(:)
    real(REAL32), intent(out), optional, target :: u(:,:), vt(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldu, ldvt, lwork, minmn, allocation_status, deallocation_status
    real(REAL32), target  :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL32), pointer :: local_u(:,:), local_vt(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    integer, pointer :: iwork(:)
    logical :: job_a, job_s, job_o
    local_u => null()
    local_vt => null()
    work => null()
    rwork => null()
    iwork => null()
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnAaSsOo', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    job_a = local_jobz == 'A' .or. local_jobz == 'a'
    job_s = local_jobz == 'S' .or. local_jobz == 's'
    job_o = local_jobz == 'O' .or. local_jobz == 'o'

    ! U is written for 'A'/'S', and for 'O' when M < N
    if (present(u)) then
        if ((job_a .and. (size(u,1) < max(1,m) .or. size(u,2) < m)) .or. &
            (job_s .and. (size(u,1) < max(1,m) .or. size(u,2) < minmn)) .or. &
            (job_o .and. m < n .and. (size(u,1) < max(1,m) .or. size(u,2) < m))) then
            local_info = -1001
            goto 404
        end if
        local_u => u
        ldu = max(1,size(u,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m < n)) then
            local_info = -1001
            goto 404
        end if
        local_u => l_a2
        ldu = 1
    end if

    ! VT is written for 'A'/'S', and for 'O' when M >= N
    if (present(vt)) then
        if ((job_a .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n)) .or. &
            (job_s .and. (size(vt,1) < minmn .or. size(vt,2) < n)) .or. &
            (job_o .and. m >= n .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n))) then
            local_info = -1001
            goto 404
        end if
        local_vt => vt
        ldvt = max(1,size(vt,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m >= n)) then
            local_info = -1001
            goto 404
        end if
        local_vt => l_b2
        ldvt = 1
    end if

    allocate(iwork(max(1,8*minmn)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                      s_work, lwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                          work, lwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesdd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesdd:f77_gesdd]].
!> See also: [[mfi_gesdd]], [[f77_gesdd]].
!> Computes the singular value decomposition using a divide and conquer
!> algorithm: \( A = U \Sigma V^T \) ( \( V^H \) for complex types).
!>
!> `jobz` selects how much is computed (default `'N'`):
!> - `'N'`: singular values only (`u`/`vt` are ignored)
!> - `'A'`: all of `U` (`m x m`) and `VT` (`n x n`)
!> - `'S'`: the first `min(m,n)` singular vectors (`U` is `m x min(m,n)`,
!>   `VT` is `min(m,n) x n`)
!> - `'O'`: if `m >= n`, the first `n` columns of `U` overwrite `A` and
!>   `VT` (`n x n`) is returned; if `m < n`, the first `m` rows of `V^H`
!>   overwrite `A` and `U` (`m x m`) is returned
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: SVD did not converge); MFI's own errors use
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dgesdd(a, s, u, vt, jobz, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: s(:)
    real(REAL64), intent(out), optional, target :: u(:,:), vt(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldu, ldvt, lwork, minmn, allocation_status, deallocation_status
    real(REAL64), target  :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL64), pointer :: local_u(:,:), local_vt(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    integer, pointer :: iwork(:)
    logical :: job_a, job_s, job_o
    local_u => null()
    local_vt => null()
    work => null()
    rwork => null()
    iwork => null()
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnAaSsOo', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    job_a = local_jobz == 'A' .or. local_jobz == 'a'
    job_s = local_jobz == 'S' .or. local_jobz == 's'
    job_o = local_jobz == 'O' .or. local_jobz == 'o'

    ! U is written for 'A'/'S', and for 'O' when M < N
    if (present(u)) then
        if ((job_a .and. (size(u,1) < max(1,m) .or. size(u,2) < m)) .or. &
            (job_s .and. (size(u,1) < max(1,m) .or. size(u,2) < minmn)) .or. &
            (job_o .and. m < n .and. (size(u,1) < max(1,m) .or. size(u,2) < m))) then
            local_info = -1001
            goto 404
        end if
        local_u => u
        ldu = max(1,size(u,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m < n)) then
            local_info = -1001
            goto 404
        end if
        local_u => l_a2
        ldu = 1
    end if

    ! VT is written for 'A'/'S', and for 'O' when M >= N
    if (present(vt)) then
        if ((job_a .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n)) .or. &
            (job_s .and. (size(vt,1) < minmn .or. size(vt,2) < n)) .or. &
            (job_o .and. m >= n .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n))) then
            local_info = -1001
            goto 404
        end if
        local_vt => vt
        ldvt = max(1,size(vt,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m >= n)) then
            local_info = -1001
            goto 404
        end if
        local_vt => l_b2
        ldvt = 1
    end if

    allocate(iwork(max(1,8*minmn)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                      s_work, lwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                          work, lwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesdd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesdd:f77_gesdd]].
!> See also: [[mfi_gesdd]], [[f77_gesdd]].
!> Computes the singular value decomposition using a divide and conquer
!> algorithm: \( A = U \Sigma V^T \) ( \( V^H \) for complex types).
!>
!> `jobz` selects how much is computed (default `'N'`):
!> - `'N'`: singular values only (`u`/`vt` are ignored)
!> - `'A'`: all of `U` (`m x m`) and `VT` (`n x n`)
!> - `'S'`: the first `min(m,n)` singular vectors (`U` is `m x min(m,n)`,
!>   `VT` is `min(m,n) x n`)
!> - `'O'`: if `m >= n`, the first `n` columns of `U` overwrite `A` and
!>   `VT` (`n x n`) is returned; if `m < n`, the first `m` rows of `V^H`
!>   overwrite `A` and `U` (`m x m`) is returned
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: SVD did not converge); MFI's own errors use
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cgesdd(a, s, u, vt, jobz, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: s(:)
    complex(REAL32), intent(out), optional, target :: u(:,:), vt(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldu, ldvt, lwork, minmn, allocation_status, deallocation_status
    integer :: lrwork
    complex(REAL32), target  :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL32), pointer :: local_u(:,:), local_vt(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    integer, pointer :: iwork(:)
    logical :: job_a, job_s, job_o
    local_u => null()
    local_vt => null()
    work => null()
    rwork => null()
    iwork => null()
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnAaSsOo', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    job_a = local_jobz == 'A' .or. local_jobz == 'a'
    job_s = local_jobz == 'S' .or. local_jobz == 's'
    job_o = local_jobz == 'O' .or. local_jobz == 'o'

    ! U is written for 'A'/'S', and for 'O' when M < N
    if (present(u)) then
        if ((job_a .and. (size(u,1) < max(1,m) .or. size(u,2) < m)) .or. &
            (job_s .and. (size(u,1) < max(1,m) .or. size(u,2) < minmn)) .or. &
            (job_o .and. m < n .and. (size(u,1) < max(1,m) .or. size(u,2) < m))) then
            local_info = -1001
            goto 404
        end if
        local_u => u
        ldu = max(1,size(u,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m < n)) then
            local_info = -1001
            goto 404
        end if
        local_u => l_a2
        ldu = 1
    end if

    ! VT is written for 'A'/'S', and for 'O' when M >= N
    if (present(vt)) then
        if ((job_a .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n)) .or. &
            (job_s .and. (size(vt,1) < minmn .or. size(vt,2) < n)) .or. &
            (job_o .and. m >= n .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n))) then
            local_info = -1001
            goto 404
        end if
        local_vt => vt
        ldvt = max(1,size(vt,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m >= n)) then
            local_info = -1001
            goto 404
        end if
        local_vt => l_b2
        ldvt = 1
    end if

    allocate(iwork(max(1,8*minmn)), stat=allocation_status)
    if (allocation_status == 0) then
        lrwork = max(1, 5*minmn*minmn + 7*minmn, &
                       2*max(m,n)*minmn + 2*minmn*minmn + minmn)
        allocate(rwork(lrwork), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                      s_work, lwork, rwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                          work, lwork, rwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesdd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesdd:f77_gesdd]].
!> See also: [[mfi_gesdd]], [[f77_gesdd]].
!> Computes the singular value decomposition using a divide and conquer
!> algorithm: \( A = U \Sigma V^T \) ( \( V^H \) for complex types).
!>
!> `jobz` selects how much is computed (default `'N'`):
!> - `'N'`: singular values only (`u`/`vt` are ignored)
!> - `'A'`: all of `U` (`m x m`) and `VT` (`n x n`)
!> - `'S'`: the first `min(m,n)` singular vectors (`U` is `m x min(m,n)`,
!>   `VT` is `min(m,n) x n`)
!> - `'O'`: if `m >= n`, the first `n` columns of `U` overwrite `A` and
!>   `VT` (`n x n`) is returned; if `m < n`, the first `m` rows of `V^H`
!>   overwrite `A` and `U` (`m x m`) is returned
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: SVD did not converge); MFI's own errors use
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zgesdd(a, s, u, vt, jobz, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: s(:)
    complex(REAL64), intent(out), optional, target :: u(:,:), vt(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldu, ldvt, lwork, minmn, allocation_status, deallocation_status
    integer :: lrwork
    complex(REAL64), target  :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL64), pointer :: local_u(:,:), local_vt(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    integer, pointer :: iwork(:)
    logical :: job_a, job_s, job_o
    local_u => null()
    local_vt => null()
    work => null()
    rwork => null()
    iwork => null()
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnAaSsOo', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    job_a = local_jobz == 'A' .or. local_jobz == 'a'
    job_s = local_jobz == 'S' .or. local_jobz == 's'
    job_o = local_jobz == 'O' .or. local_jobz == 'o'

    ! U is written for 'A'/'S', and for 'O' when M < N
    if (present(u)) then
        if ((job_a .and. (size(u,1) < max(1,m) .or. size(u,2) < m)) .or. &
            (job_s .and. (size(u,1) < max(1,m) .or. size(u,2) < minmn)) .or. &
            (job_o .and. m < n .and. (size(u,1) < max(1,m) .or. size(u,2) < m))) then
            local_info = -1001
            goto 404
        end if
        local_u => u
        ldu = max(1,size(u,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m < n)) then
            local_info = -1001
            goto 404
        end if
        local_u => l_a2
        ldu = 1
    end if

    ! VT is written for 'A'/'S', and for 'O' when M >= N
    if (present(vt)) then
        if ((job_a .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n)) .or. &
            (job_s .and. (size(vt,1) < minmn .or. size(vt,2) < n)) .or. &
            (job_o .and. m >= n .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n))) then
            local_info = -1001
            goto 404
        end if
        local_vt => vt
        ldvt = max(1,size(vt,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m >= n)) then
            local_info = -1001
            goto 404
        end if
        local_vt => l_b2
        ldvt = 1
    end if

    allocate(iwork(max(1,8*minmn)), stat=allocation_status)
    if (allocation_status == 0) then
        lrwork = max(1, 5*minmn*minmn + 7*minmn, &
                       2*max(m,n)*minmn + 2*minmn*minmn + minmn)
        allocate(rwork(lrwork), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                      s_work, lwork, rwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                          work, lwork, rwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesdd', local_info)
    end if
end subroutine
end module

