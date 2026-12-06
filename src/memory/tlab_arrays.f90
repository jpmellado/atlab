module TLab_Arrays
    use TLab_Constants, only: wp
    implicit none
    save

    ! Eulerian fields
    real(wp), allocatable, target :: qMem(:)        ! flow variables
    real(wp), allocatable, target :: sMem(:)        ! scalar variables
    real(wp), allocatable, target :: tMem(:)        ! temporary variables

    ! work/scratch space
    real(wp), allocatable, target :: w1Mem(:)       ! 1d work/scratch space
    real(wp), allocatable, target :: w2Mem(:)       ! 2d work/scratch space
    real(wp), allocatable, target :: wrk3d(:)       ! 3d work/scratch space

    real(wp), pointer :: q(:, :) => null()
    real(wp), pointer :: s(:, :) => null()
    real(wp), pointer :: txc(:, :) => null()

    real(wp), pointer :: wrk1d(:, :) => null()
    real(wp), pointer :: wrk2d(:, :) => null()

end module TLab_Arrays
