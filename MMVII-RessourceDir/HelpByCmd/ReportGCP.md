# Help for command ReportGCP

**Table of Contents**
- [Description](#description)
- [VisuResult](#visualresult)
- [StatisticalResult](#statisticalresult)


# Description
This command generate report on quality of orientation relative to a set of Ground 
control point. It generate two kind of information :
- ** statisical information in csv format , these file are generated in the  ReportDir of the application
- ** visual information that contain a visualization of the residual for each camera an, optionnaly, for each image,
     these result are stored in the VisuDir of the application

#statisticalresult

Generate the following csv file
- ** ByCam.csv  : residual of projection in pixel, agregated by camera, usable to analyse internal calibration quality
- ** ByGCP.csv  : residual of projection in pixel, agregated by 3D point, usable to analyse internal calibration quality
- ** ByGCP\_3D.csv  : differnce in ground coordinate between 3D coordinate and budle intesection
- ** ByGCP\_3D\_Stat.csv  : statistique on valude of  ByGCP\_3D.csv (average ...)
- ** ByImage.csv : residual of projection in pixel, agregated by images, usable to analyse pose estimation quality
- ** Detail.csv : residual of projection in pixel for each point/image, usable to analyse outliers
- ** MissedPoint.csv : points not observable, not detected, too close to the border or projected outside the image


#visualresult
For each camera ABC, the following low resolution images are generated to anlyse the distribution of GCP on the sensor and 
the bias of reprojection :

- ** Weight\_Raw\_ABC  : raw distribution of point on the sensor plane (generally sparse )
- ** Weight\_Filtered\_ABC  : filtered distribution of point on the sensor plane (smooth)
- **  x\_Filtered\_ABC and  y\_Filtered\_ABC average of reprojection error, usable to detect spatial bias

When the optional vector ParamFV (generate vector field) is used, a  visualaition  is genrated for each image ABC, that show for each GCP if it is
detected and, if it is,  show the vector between detection and projection . 

- ** note ParamFV= [Mul,Witdh?=1,Ray?=4,Zoom?=1,JPeg?=1]
- ** for each detected GCP, a vector is drawn with an amplification of Mul and a witdh Witdh
- ** for each undected GGP, a circle is drawn a the center of projection  and  of ray Ray
- ** Zoom indicate the reduction factor
- ** JPeg indicate if Jpeg/Tiff format is used





