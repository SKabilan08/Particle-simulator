module dem_module
  implicit none
contains

! -----------------------------
! Initialize particles
! -----------------------------
subroutine initialize_particles(x, v, mass, radius)
  implicit none
  real(8), intent(out) :: x(:,:), v(:,:), mass(:), radius(:)
  integer :: i

  do i = 1, size(x,1)
     call random_number(x(i,:))
     x(i,:) = 0.2d0 + 0.2d0 * x(i,:)  ! height for free fall

     call random_number(v(i,:))
     v(i,:) = (v(i,:) - 0.5d0) * 2.0d0
     mass(i) = 1.0d0
     radius(i) = 0.02d0
     !v(i,:) = 0.00d0
     !v(i,1)= 2.00d0
     !v(i,2)= 1.00d0
     !v(i,3)= 5.00d0
  end do

end subroutine


! -----------------------------
! Gravity force
! -----------------------------
subroutine gravity_force(N, f, mass)
  implicit none
  integer, intent(in) :: N
  real(8), intent(in) :: mass(N)
  real(8), intent(inout) :: f(N,3)

  integer :: i
  real(8), parameter :: g = 9.810d0

  do i = 1, N
     f(i,3) = f(i,3) - mass(i)*g
  end do

end subroutine


! -----------------------------
! Particle contact force
! -----------------------------
subroutine contact_force(N, x, v, f, radius)
  implicit none
  integer, intent(in) :: N
  real(8), intent(in) :: x(N,3), v(N,3), radius(N)
  real(8), intent(inout) :: f(N,3)

  integer :: i, j
  real(8) :: dx(3), dv(3), nvec(3)
  real(8) :: dist, overlap, vij_n
  real(8), parameter :: k = 1.0d4
  real(8), parameter :: gamma = 10.0d0

  do i = 1, N
     do j = i+1, N

        dx = x(i,:) - x(j,:)
        dist = sqrt(sum(dx**2))

        overlap = (radius(i) + radius(j)) - dist

        if (overlap > 0.0d0 .and. dist > 1.0d-12) then

           nvec = dx / dist
           dv = v(i,:) - v(j,:)
           vij_n = sum(dv * nvec)

           f(i,:) = f(i,:) + (k*overlap)*nvec - gamma*vij_n*nvec
           f(j,:) = f(j,:) - (k*overlap)*nvec + gamma*vij_n*nvec

        end if

     end do
  end do

end subroutine


! -----------------------------
! Wall force
! -----------------------------
subroutine wall_force(N, x, v, f, radius)
  implicit none
  integer, intent(in) :: N
  real(8), intent(in) :: x(N,3), v(N,3), radius(N)
  real(8), intent(inout) :: f(N,3)

  integer :: i
  real(8), parameter :: L = 1.0d0
  real(8), parameter :: k = 1.0d4
  real(8), parameter :: gamma = 10.0d0
  real(8) :: overlap, vn

  do i = 1, N

     ! -------- x-direction --------
     if (x(i,1) < radius(i)) then
        overlap = radius(i) - x(i,1)
        vn = v(i,1)
        if (vn < 0.0d0) then
           f(i,1) = f(i,1) + k*overlap - gamma*vn
        else
           f(i,1) = f(i,1) + k*overlap
        end if
     end if

     if (x(i,1) > L - radius(i)) then
        overlap = x(i,1) - (L - radius(i))
        vn = v(i,1)
        if (vn > 0.0d0) then
           f(i,1) = f(i,1) - k*overlap - gamma*vn
        else
           f(i,1) = f(i,1) - k*overlap
        end if
     end if

     ! -------- y-direction --------
     if (x(i,2) < radius(i)) then
        overlap = radius(i) - x(i,2)
        vn = v(i,2)
        if (vn < 0.0d0) then
           f(i,2) = f(i,2) + k*overlap - gamma*vn
        else
           f(i,2) = f(i,2) + k*overlap
        end if
     end if

     if (x(i,2) > L - radius(i)) then
        overlap = x(i,2) - (L - radius(i))
        vn = v(i,2)
        if (vn > 0.0d0) then
           f(i,2) = f(i,2) - k*overlap - gamma*vn
        else
           f(i,2) = f(i,2) - k*overlap
        end if
     end if

     ! -------- z-direction --------
     if (x(i,3) < radius(i)) then
        overlap = radius(i) - x(i,3)
        vn = v(i,3)
        if (vn < 0.0d0) then
           f(i,3) = f(i,3) + k*overlap - gamma*vn
        else
           f(i,3) = f(i,3) + k*overlap
        end if
     end if

     if (x(i,3) > L - radius(i)) then
        overlap = x(i,3) - (L - radius(i))
        vn = v(i,3)
        if (vn > 0.0d0) then
           f(i,3) = f(i,3) - k*overlap - gamma*vn
        else
           f(i,3) = f(i,3) - k*overlap
        end if
     end if

  end do

end subroutine


! -----------------------------
! Integrate motion
! -----------------------------
subroutine integrate(N, x, v, f, mass, dt)
  implicit none
  integer, intent(in) :: N
  real(8), intent(inout) :: x(N,3), v(N,3)
  real(8), intent(in) :: f(N,3), mass(N), dt

  integer :: i

  do i = 1, N
     v(i,:) = v(i,:) + (f(i,:)/mass(i)) * dt
     x(i,:) = x(i,:) + v(i,:) * dt
  end do

end subroutine


! -----------------------------
! Kinetic energy
! -----------------------------
subroutine kinetic_energy(N, v, mass, KE)
  implicit none
  integer, intent(in) :: N
  real(8), intent(in) :: v(N,3), mass(N)
  real(8), intent(out) :: KE

  integer :: i
  KE = 0.0d0

  do i = 1, N
     KE = KE + 0.5d0 * mass(i) * sum(v(i,:)**2)
  end do

end subroutine

end module dem_module


! =============================
! MAIN PROGRAM
! =============================
program dem_solver
  use dem_module
  implicit none

  integer, parameter :: N = 1
  integer, parameter :: steps = 100
  real(8), parameter :: dt = 1.0d-2

  real(8) :: x(N,3), v(N,3), f(N,3)
  real(8) :: mass(N), radius(N)
  real(8) :: KE

  integer :: step, i

  call initialize_particles(x, v, mass, radius)

  open(10, file="Withdamp.dat")

  do step = 1, steps

     f = 0.0d0

     call gravity_force(N, f, mass)
     call contact_force(N, x, v, f, radius)
     call wall_force(N, x, v, f, radius)

     call integrate(N, x, v, f, mass, dt)

     call kinetic_energy(N, v, mass, KE)

     do i = 1, N
     write(10,'(F8.4,1X,I3,1X,3F10.5,1X,3F10.5,1X,3F10.5,1X,E16.6)') &
     step*dt, i, &
     x(i,1), x(i,2), x(i,3), &
     v(i,1), v(i,2), v(i,3), &
     f(i,1), f(i,2), f(i,3), &
     KE
     end do

     if (mod(step,100) == 0) then
        print *, "Step:", step, " z:", x(1,3)
     end if

  end do

  close(10)

  print *, "Simulation complete."

end program dem_solver
