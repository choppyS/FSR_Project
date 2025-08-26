##### **Simulation of Controllers**

=========================



This project provides the simulation framework for four different control strategies applied to the system under study.







###### **Execution Instructions**

----------------------

1\. Open the file "main.m" ("Files" folder) in MATLAB.

2\. Run the script to start the simulation.







###### **Controller Selection**

--------------------

The controller type can be specified at line 155 of "main.m", where the variable "controller\_type" must be assigned a value between 1 and 5:



1 -> Linear Quadratic Regulator (LQR)

2 -> Adaptive Model Predictive Control (Adaptive MPC)

3 -> Proportional–Integral–Derivative (PID)

4 -> Input–Output Linearization (I/O Linearization)

5 -> Video generation mode (saves data for all controllers)



Note: Option 5 does not run a standalone controller; instead, it collects the results of all four controllers in order to generate the comparative simulation video.







###### **Running Multiple Controllers**

----------------------------

If more than one controller needs to be executed within the same session, use the "Run Section" command starting from line 147 of "main.m".







###### **Simulation Results**

------------------

To visualize the tracking performance of the controllers, play the video file "controllers\_simulation" in "Video" folder.



